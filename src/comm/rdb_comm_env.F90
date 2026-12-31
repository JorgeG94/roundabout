!! Communication environment — the ONLY backend.
!!
!! This module always talks to `pic_mpi_lib`; whether that is a real MPI library or pic-mpi's
!! serial backend is pic-mpi's build-time choice (`PIC_ENABLE_MPI`). The single-rank contract
!! every collective call site must honour (never reach point-to-point or a collective at one
!! rank: take the local path) is in the `rdb_ocean_halo` module header and at each
!! `halo_allreduce_*`.
module rdb_comm_env
   !! Wraps pic_mpi_lib for MPI init/finalize, rank/size queries,
   !! broadcast, abort, and per-node GPU binding.
   !!
   !! Two-phase initialisation:
   !!   1. comm_env_init()   — basic MPI, cache world rank/size
   !!   2. comm_env_setup_roles(use_io_server) — split comms, assign roles, bind GPU
   !!
   !! When use_io_server is enabled, the last rank on each node that has at
   !! least two becomes a dedicated I/O server (no GPU, no solver; it runs
   !! `rdb_io_server`). All solver/decomp/halo operations use compute_comm
   !! (excludes I/O ranks). When disabled, compute_comm = comm_world.
   !!
   !! `comm_env_push_compute_comm` / `comm_env_pop_compute_comm` are a
   !! TEST/TOOLING-ONLY seam: a one-level override of what
   !! `comm_env_compute_comm()`, `comm_env_compute_rank()` and
   !! `comm_env_compute_size()` return, for tests that run an engine over
   !! something other than the real job communicator (see their docstrings
   !! below). Production code never calls them.

   use pic_mpi_lib, only: comm_t, comm_world, pic_mpi_init, pic_mpi_finalize, &
                          bcast, abort_comm, allreduce, MPI_SUM
   use rdb_constants, only: wp
#ifdef RDB_HAS_OPENACC_RUNTIME
   ! On NVHPC and Cray, stdpar (do concurrent) dispatches through the
   ! OpenACC runtime regardless of whether -acc= is on, so the openacc
   ! module is always available and is needed to bind the stdpar device
   ! under multi-GPU MPI — even on the OpenMP backend (e.g. -mp=gpu on
   ! NVHPC or -h omp on Cray with -acc= off). Sentinel set by
   ! cmake/compiler_flags.cmake.
   use openacc, only: acc_get_device_num, acc_get_device_type, &
                      acc_set_device_num, acc_device_default, &
                      acc_get_num_devices
#endif
#ifdef _OPENMP
   use omp_lib, only: omp_set_default_device, omp_get_num_devices
#endif
   use, intrinsic :: iso_fortran_env, only: output_unit
   implicit none
   private

   public :: comm_env_init
   public :: comm_env_setup_roles
   public :: comm_env_finalize
   public :: comm_env_rank
   public :: comm_env_size
   public :: comm_env_bcast_real
   public :: comm_env_abort
   public :: comm_env_is_io_server
   public :: comm_env_io_server_rank
   public :: comm_env_n_io_servers
   public :: comm_env_io_server_ranks
   public :: comm_env_io_comm
   public :: comm_env_compute_world_ranks
   public :: comm_env_compute_comm
   public :: comm_env_global_comm
   public :: comm_env_compute_rank
   public :: comm_env_compute_size
   public :: comm_env_node_compute_ranks
   public :: comm_env_node_n_compute
   public :: comm_env_push_compute_comm
   public :: comm_env_pop_compute_comm

   type(comm_t), save :: comm_global
      !! Global MPI communicator (cached after init)
   type(comm_t), save :: comm_compute
      !! Compute-only communicator (excludes I/O ranks)
   logical, save :: env_initialised = .false.
      !! True between comm_env_init and comm_env_finalize; makes init idempotent and finalize a
      !! no-op when MPI was never initialised.
   logical, save :: roles_initialised = .false.
      !! True between comm_env_setup_roles and comm_env_finalize; makes setup_roles idempotent
      !! (the bundled fpm test binary reaches it once per test module).
   integer, save :: cached_rank = -1
   integer, save :: cached_size = -1
   integer, save :: cached_compute_rank = -1
   integer, save :: cached_compute_size = -1
   logical, save :: cached_is_io_server = .false.
   integer, save :: cached_io_server_rank = -1
      !! World rank of this node's I/O server (-1 if none)
   type(comm_t), save :: comm_io
      !! Duplicate of the global communicator that carries only the I/O server messages. Valid only
      !! when there is a server.
   integer, save, allocatable :: cached_io_server_ranks(:)
      !! World ranks of all the I/O servers, ascending (empty without `use_io_server`)
   integer, save, allocatable :: cached_compute_world_ranks(:)
      !! World rank of each compute rank, `(1)` for compute rank 0
   integer, save :: cached_node_n_compute = 0
      !! Number of compute ranks on this node
   integer, save, allocatable :: cached_node_compute_ranks(:)
      !! World ranks of compute processes on this node

   integer, parameter :: COMPUTE_COMM_OVERRIDE_MAX_DEPTH = 1
      !! TEST/TOOLING-ONLY. One-level stack depth for `comm_env_push_compute_comm` /
      !! `comm_env_pop_compute_comm`. Kept at 1 so a forgotten pop fails loud on the next push.
   type(comm_t), save :: compute_comm_override
      !! TEST/TOOLING-ONLY override payload (valid only while
      !! `compute_comm_override_depth == 1`).
   integer, save :: compute_comm_override_depth = 0
      !! TEST/TOOLING-ONLY override stack depth, 0 or 1.
   integer, save :: compute_comm_override_rank = 0
      !! TEST/TOOLING-ONLY: `compute_comm_override%rank()`, cached at the push.
   integer, save :: compute_comm_override_size = 1
      !! TEST/TOOLING-ONLY: `compute_comm_override%size()`, cached at the push.

contains

   subroutine comm_env_init()
      !! Phase 1: Initialise MPI, cache world rank/size
      !! Call this before reading config.  Idempotent: a second call is a
      !! no-op, so multiple entry points / testdrive cases can call it.
      if (env_initialised) return
      call pic_mpi_init()
      comm_global = comm_world()
      cached_rank = comm_global%rank()
      cached_size = comm_global%size()

      ! Default: all ranks are compute, compute_comm = comm_world
      comm_compute = comm_global
      cached_compute_rank = cached_rank
      cached_compute_size = cached_size
      env_initialised = .true.
   end subroutine comm_env_init

   subroutine comm_env_setup_roles(use_io_server)
      !! Phase 2: Assign roles (I/O server vs compute), bind GPU
      !! Call this after reading config, before decomp/solver init.
      !! Idempotent: a second call before comm_env_finalize is a no-op and keeps the roles
      !! the first call assigned.
      logical, intent(in) :: use_io_server
         !! Dedicate one rank per node as I/O server

      type(comm_t) :: node_comm
      integer :: node_rank, node_size, gpu_rank, i, n_dev
      integer, allocatable :: world_ranks(:), is_server(:)

      if (roles_initialised) return

      ! Compute node-local rank for GPU binding and I/O server assignment
      node_comm = comm_global%split()
      node_rank = node_comm%rank()
      node_size = node_comm%size()

      cached_is_io_server = use_io_server .and. node_size > 1 .and. node_rank == node_size - 1

      ! Who serves I/O, over the whole job. A node with a single rank has none to spare, so the nodes
      ! may differ and every collective below must be reached by every rank.
      allocate (is_server(0:cached_size - 1), source=0)
      if (cached_is_io_server) is_server(cached_rank) = 1
      if (use_io_server .and. cached_size > 1) call allreduce(comm_global, is_server, op=MPI_SUM)
      cached_io_server_ranks = pack([(i, i=0, cached_size - 1)], is_server == 1)
      cached_compute_world_ranks = pack([(i, i=0, cached_size - 1)], is_server == 0)

      if (size(cached_io_server_ranks) > 0) then
         ! Compute communicator (excludes I/O ranks; it keeps the world order)
         comm_compute = comm_global%split_by(is_server(cached_rank))
         comm_io = comm_global%duplicate()
      else
         comm_compute = comm_global
      end if
      cached_compute_rank = comm_compute%rank()
      cached_compute_size = comm_compute%size()

      if (use_io_server .and. node_size > 1) then
         ! Broadcast I/O server's world rank to all ranks on this node
         cached_io_server_rank = cached_rank
         call bcast(node_comm, cached_io_server_rank, 1, node_size - 1)

         ! Gather world ranks of all node-local processes to build
         ! the compute rank list (exclude the I/O server)
         ! Use bcast from each rank as a simple allgather substitute
         allocate (world_ranks(0:node_size - 1))
         do i = 0, node_size - 1
            world_ranks(i) = cached_rank
            call bcast(node_comm, world_ranks(i), 1, i)
         end do

         cached_node_n_compute = node_size - 1
         allocate (cached_node_compute_ranks(cached_node_n_compute))
         do i = 0, node_size - 2
            cached_node_compute_ranks(i + 1) = world_ranks(i)
         end do
         deallocate (world_ranks)

         ! GPU binding: compute ranks bind to their node-local rank
         gpu_rank = node_rank
      else
         ! No I/O server on this node: all its ranks are compute
         cached_io_server_rank = -1
         cached_node_n_compute = node_size
         allocate (cached_node_compute_ranks(node_size))
         do i = 0, node_size - 1
            cached_node_compute_ranks(i + 1) = cached_rank - node_rank + i
         end do
         gpu_rank = node_rank
      end if

      call node_comm%finalize()

      ! Bind GPU (compute ranks only). Two API calls are needed when both `do concurrent`
      ! (stdpar) and `!$omp target` regions co-exist:
      !   * acc_set_device_num: selects the OpenACC runtime device that stdpar (NVHPC, Cray)
      !     dispatches `do concurrent` to (RDB_HAS_OPENACC_RUNTIME in compiler_flags).
      !   * omp_set_default_device: selects the OpenMP target device for `!$omp target` regions
      !     on the dc-openmp backend (active when -mp= / -fopenmp is on).
      ! On the OpenACC backend only the first fires; on the OpenMP backend both do.
      ! acc_device_default lets the runtime pick the device kind (NVIDIA, AMD, etc.).
      if (.not. cached_is_io_server) then
#ifdef RDB_HAS_OPENACC_RUNTIME
         ! Clamp the node-local GPU index to the number of devices this process can see. With all
         ! GPUs visible this is a no-op (mod(node_rank, ndev) == node_rank for node_rank < ndev).
         ! When the launcher pins one GPU per rank via CUDA_VISIBLE_DEVICES only device 0 is
         ! visible, so the rank binds its own GPU and the CUDA-aware-MPI primary context lands
         ! there too. Ranks > GPUs (over-subscription) bind round-robin. Portable choice: the
         ! spec calls out-of-range device nums undefined.
         n_dev = acc_get_num_devices(acc_device_default)
         if (n_dev > 0) gpu_rank = mod(gpu_rank, n_dev)
         call acc_set_device_num(gpu_rank, acc_device_default)
#endif
#ifdef _OPENMP
         ! Same clamp for the OpenMP device. A launcher that pins one GPU or tile
         ! per rank (Aurora's gpu_tile_compact.sh sets ZE_AFFINITY_MASK) leaves
         ! one device, number 0; device `node_rank` would then be out of range,
         ! and OpenMP treats device num == num devices as the HOST, so every
         ! target region of ranks > 0 quietly ran on the CPU.
         n_dev = omp_get_num_devices()
         if (n_dev > 0) gpu_rank = mod(gpu_rank, n_dev)
         call omp_set_default_device(gpu_rank)
#endif
         call print_gpu_binding(gpu_rank)
      end if
      roles_initialised = .true.

   end subroutine comm_env_setup_roles

   subroutine print_gpu_binding(requested_gpu)
      !! Per-rank one-shot diagnostic: world rank -> requested device num / actual device num
      !! reported by the OpenACC runtime, to confirm each rank binds its own GPU.
      integer, intent(in) :: requested_gpu
      integer :: actual_dev

#ifdef RDB_HAS_OPENACC_RUNTIME
      ! Works on either backend: stdpar+OpenACC and -mp=gpu / -h omp
      ! both keep the OpenACC runtime live, and acc_get_device_num
      ! reports the same device that stdpar/-acc dispatches against.
      actual_dev = acc_get_device_num(acc_get_device_type())
#else
      actual_dev = -1
#endif
#ifdef RDB_GPU_OFFLOAD
      write (output_unit, "(A,I0,A,I0,A,I0,A,I0,A,I0)") &
         "GPU: world_rank=", cached_rank, &
         "/", cached_size, &
         " compute_rank=", cached_compute_rank, &
         " requested_device=", requested_gpu, &
         " device=", actual_dev
      if (cached_rank == 0) then
#ifdef RDB_CUDA_AWARE_MPI
         write (output_unit, "(A)") "MPI: halo device buffers, CUDA-aware declaration ON"
#else
         write (output_unit, "(A)") "MPI: halo device buffers, CUDA-aware declaration OFF"
#endif
      end if
#else
      write (output_unit, "(A,I0,A,I0,A,I0)") &
         "CPU: world_rank=", cached_rank, "/", cached_size, " compute_rank=", cached_compute_rank
#endif
      flush (output_unit)
   end subroutine print_gpu_binding

   subroutine comm_env_finalize()
      !! Finalise MPI. No-op if the comm-env was never initialised, so it is safe to call
      !! unconditionally at program exit (the shared per-test main does).
      if (.not. env_initialised) return
      if (allocated(cached_node_compute_ranks)) deallocate (cached_node_compute_ranks)
      if (comm_env_n_io_servers() > 0) call comm_io%finalize()
      if (allocated(cached_io_server_ranks)) deallocate (cached_io_server_ranks)
      if (allocated(cached_compute_world_ranks)) deallocate (cached_compute_world_ranks)
      cached_is_io_server = .false.
      call comm_global%finalize()
      call pic_mpi_finalize()
      env_initialised = .false.
      roles_initialised = .false.
   end subroutine comm_env_finalize

   function comm_env_rank() result(rank)
      !! Return this process's world MPI rank
      integer :: rank
      rank = cached_rank
   end function comm_env_rank

   function comm_env_size() result(nprocs)
      !! Return total number of MPI processes (including I/O ranks)
      integer :: nprocs
      nprocs = cached_size
   end function comm_env_size

   function comm_env_compute_rank() result(rank)
      !! Return this process's rank in the compute communicator (in the override communicator
      !! while a TEST/TOOLING-ONLY `comm_env_push_compute_comm` override is active).
      integer :: rank
      if (compute_comm_override_depth > 0) then
         rank = compute_comm_override_rank
      else
         rank = cached_compute_rank
      end if
   end function comm_env_compute_rank

   function comm_env_compute_size() result(nprocs)
      !! Return number of compute ranks; the override communicator's size
      !! while a TEST/TOOLING-ONLY `comm_env_push_compute_comm` override is active.
      integer :: nprocs
      if (compute_comm_override_depth > 0) then
         nprocs = compute_comm_override_size
      else
         nprocs = cached_compute_size
      end if
   end function comm_env_compute_size

   function comm_env_compute_comm() result(comm)
      !! Return the compute-only communicator. Falls back to comm_world() if comm_env_init has
      !! not been called (e.g. tests that use raw MPI_Init).
      !!
      !! TEST/TOOLING-ONLY: an active `comm_env_push_compute_comm` override is returned instead.
      !! Every caller reads this fresh at call time, so the override reaches every collective
      !! issued while it is pushed.
      type(comm_t) :: comm
      if (compute_comm_override_depth > 0) then
         comm = compute_comm_override
      else if (cached_rank >= 0) then
         comm = comm_compute
      else
         comm = comm_world()
      end if
   end function comm_env_compute_comm

   subroutine comm_env_push_compute_comm(comm)
      !! TEST/TOOLING-ONLY. Overrides `comm_env_compute_comm()`, `comm_env_compute_rank()` and
      !! `comm_env_compute_size()` to report `comm` until the matching `comm_env_pop_compute_comm()`.
      !! Lets a serial reference engine run on every rank at once: under a per-rank
      !! self-communicator every collective it issues (in-step global sums, the kappa-shear load
      !! balance, the console report) is an identity op instead of combining `nprocs` replicas.
      !! The MPI tests' `run_one` push it around a whole serial run: set up, step and tear an engine
      !! down under ONE override (kappa-shear sizes its load-balance buffers from
      !! `comm_env_compute_size()` at setup). `comm_env_node_*`, `comm_env_rank`/`_size` keep the real
      !! job values. One level only: a nested push fails loud. Not for production code.
      type(comm_t), intent(in) :: comm
      if (compute_comm_override_depth >= COMPUTE_COMM_OVERRIDE_MAX_DEPTH) then
         error stop "comm_env_push_compute_comm: override already active "// &
            "(one-level stack) -- call comm_env_pop_compute_comm first"
      end if
      compute_comm_override = comm
      compute_comm_override_rank = comm%rank()
      compute_comm_override_size = comm%size()
      compute_comm_override_depth = compute_comm_override_depth + 1
   end subroutine comm_env_push_compute_comm

   subroutine comm_env_pop_compute_comm()
      !! TEST/TOOLING-ONLY. Pops the override pushed by `comm_env_push_compute_comm`, restoring
      !! the real compute communicator. Fails loud on pop-without-push. Does NOT finalize the
      !! popped communicator; the pusher owns that.
      if (compute_comm_override_depth <= 0) then
         error stop "comm_env_pop_compute_comm: no override active (pop without push)"
      end if
      compute_comm_override_depth = compute_comm_override_depth - 1
      compute_comm_override_rank = 0
      compute_comm_override_size = 1
   end subroutine comm_env_pop_compute_comm

   function comm_env_global_comm() result(comm)
      !! Return the cached global (world) communicator. Use this instead of
      !! `pic_mpi_lib::comm_world()` in per-step code: `comm_world()` does a collective
      !! `MPI_Comm_dup` on every call, which deadlocks if only some ranks reach it.
      !! `comm_global` is duplicated once by `comm_env_init` on every rank.
      type(comm_t) :: comm
      if (cached_rank >= 0) then
         comm = comm_global
      else
         comm = comm_world()
      end if
   end function comm_env_global_comm

   function comm_env_is_io_server() result(is_io)
      !! Return .true. if this rank is a dedicated I/O server
      logical :: is_io
      is_io = cached_is_io_server
   end function comm_env_is_io_server

   function comm_env_io_server_rank() result(rank)
      !! Return world rank of this node's I/O server (-1 if none)
      integer :: rank
      rank = cached_io_server_rank
   end function comm_env_io_server_rank

   function comm_env_n_io_servers() result(n)
      !! Number of I/O servers in the job (0 without `use_io_server`, and while a TEST/TOOLING-ONLY
      !! `comm_env_push_compute_comm` override is active: the servers know only the real compute ranks).
      integer :: n
      n = 0
      if (compute_comm_override_depth > 0) return
      if (allocated(cached_io_server_ranks)) n = size(cached_io_server_ranks)
   end function comm_env_n_io_servers

   function comm_env_io_server_ranks() result(ranks)
      !! World ranks of the I/O servers, ascending.
      integer, allocatable :: ranks(:)
      ranks = cached_io_server_ranks
   end function comm_env_io_server_ranks

   function comm_env_io_comm() result(comm)
      !! Communicator of the I/O server messages, over the world ranks. Only valid when
      !! `comm_env_n_io_servers() > 0`.
      type(comm_t) :: comm
      comm = comm_io
   end function comm_env_io_comm

   function comm_env_compute_world_ranks() result(ranks)
      !! World rank of each compute rank; element 1 is compute rank 0.
      integer, allocatable :: ranks(:)
      ranks = cached_compute_world_ranks
   end function comm_env_compute_world_ranks

   function comm_env_node_n_compute() result(n)
      !! Return number of compute ranks on this node
      integer :: n
      n = cached_node_n_compute
   end function comm_env_node_n_compute

   function comm_env_node_compute_ranks() result(ranks)
      !! Return world ranks of compute processes on this node
      integer, allocatable :: ranks(:)
      ranks = cached_node_compute_ranks
   end function comm_env_node_compute_ranks

   subroutine comm_env_bcast_real(val)
      !! Broadcast a single real(wp) scalar from compute rank 0 over `comm_env_compute_comm()`
      !! (so a TEST/TOOLING-ONLY `comm_env_push_compute_comm` override reaches it too).
      real(wp), intent(inout) :: val
      type(comm_t) :: comm
      comm = comm_env_compute_comm()
      call bcast(comm, val, 1, 0)
   end subroutine comm_env_bcast_real

   subroutine comm_env_abort(code)
      !! Abort all MPI processes with given error code
      integer, intent(in) :: code
      call abort_comm(comm_global, code)
   end subroutine comm_env_abort

end module rdb_comm_env
