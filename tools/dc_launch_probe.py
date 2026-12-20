#!/usr/bin/env python3
"""dc_launch_probe.py — per-launch cost and correctness of one `do concurrent`
kernel written four ways, to decide when `associate` can come back.

Writes <out_dir>/dc_launch_probe_M.f90 (out_dir defaults to tmp_local_artifacts/):
a derived type with M allocatable components,
all mapped once; the kernel reads two and writes a third. Forms:
  1 dt     the loop indexes s%out, s%f000, s%fLAST directly
  2 es     explicit-shape dummies (the `*_impl` pattern the code uses)
  3 ptr    local contiguous pointers set on the host
  4 assoc  `associate (o => s%out, ...)` around the loop
Each prints us/launch and ok=T/F (the answer must be 2.0). Pass a form number
to the executable to run one form only: on AMD flang `dt` crashes the process.

  python3 tools/dc_launch_probe.py 512 [out_dir]
  cd tmp_local_artifacts
  ifx -qopenmp -fopenmp-targets=spir64 -fopenmp-target-do-concurrent -O3 \
      dc_launch_probe_512.f90 -o probe            # ifx / PVC
  amdflang -O3 -fopenmp --offload-arch=gfx90a \
      -fdo-concurrent-to-openmp=device dc_launch_probe_512.f90 -o probe
  ./probe        # all forms;  ./probe 4  # associate only

Results and the conditions for lifting the `associate` ban: the
`associate` entry in docs/codebase/GOTCHAS.md. Standard library only.
"""
import os
import sys
m = int(sys.argv[1])
out_dir = sys.argv[2] if len(sys.argv) > 2 else "tmp_local_artifacts"
os.makedirs(out_dir, exist_ok=True)
last = f"f{m-1:03d}"
comps = ", ".join(f"f{i:03d}" for i in range(m))
L = f"""module dc_probe_m
  implicit none
  type st_t
    real(8), allocatable :: out(:,:,:)
    real(8), allocatable, dimension(:,:,:) :: {comps}
  end type
contains
  subroutine k_dt(s, nx, ny, nz)
    type(st_t), intent(inout) :: s
    integer, intent(in) :: nx, ny, nz
    integer :: i, j, k
    do concurrent (k=1:nz, j=1:ny, i=1:nx)
      s%out(i,j,k) = s%f000(i,j,k) + s%{last}(i,j,k)
    end do
  end subroutine
  subroutine k_es(nx, ny, nz, out, a, b)
    integer, intent(in) :: nx, ny, nz
    real(8), intent(inout) :: out(nx,ny,nz)
    real(8), intent(in), dimension(nx,ny,nz) :: a, b
    integer :: i, j, k
    do concurrent (k=1:nz, j=1:ny, i=1:nx)
      out(i,j,k) = a(i,j,k) + b(i,j,k)
    end do
  end subroutine
  subroutine k_ptr(s, nx, ny, nz)
    type(st_t), intent(inout), target :: s
    integer, intent(in) :: nx, ny, nz
    real(8), pointer, contiguous :: o(:,:,:), a(:,:,:), b(:,:,:)
    integer :: i, j, k
    o => s%out; a => s%f000; b => s%{last}
    do concurrent (k=1:nz, j=1:ny, i=1:nx)
      o(i,j,k) = a(i,j,k) + b(i,j,k)
    end do
  end subroutine
  subroutine k_assoc(s, nx, ny, nz)
    type(st_t), intent(inout) :: s
    integer, intent(in) :: nx, ny, nz
    integer :: i, j, k
    associate (o => s%out, a => s%f000, b => s%{last})
      do concurrent (k=1:nz, j=1:ny, i=1:nx)
        o(i,j,k) = a(i,j,k) + b(i,j,k)
      end do
    end associate
  end subroutine
  subroutine zero_out(s, nx, ny, nz)
    type(st_t), intent(inout) :: s
    integer, intent(in) :: nx, ny, nz
    s%out = -1
    !$omp target update to(s%out)
  end subroutine
  logical function check(s)
    type(st_t), intent(inout) :: s
    !$omp target update from(s%out)
    check = all(abs(s%out - 2d0) < 1d-12)
  end function
end module
program dc_launch_probe
  use dc_probe_m
  use omp_lib, only: omp_get_wtime
  implicit none
  integer, parameter :: nx=44, ny=40, nz=2, nrep=2000
  type(st_t), target :: s
  integer :: r, v, v0, v1, nargs
  character(len=8) :: arg
  real(8) :: t0, t(4)
  logical :: ok(4)
  character(len=6), parameter :: nm(4) = ['dt    ', 'es    ', 'ptr   ', 'assoc ']
  allocate(s%out(nx,ny,nz)); s%out = 0
"""
for i in range(m):
    L += f"  allocate(s%f{i:03d}(nx,ny,nz)); s%f{i:03d} = 1\n"
L += "  !$omp target enter data map(to: s%out)\n"
for i in range(m):
    L += f"  !$omp target enter data map(to: s%f{i:03d})\n"
L += f"""  t = 0; ok = .false.; v0 = 1; v1 = 4
  nargs = command_argument_count()
  if (nargs > 0) then
    call get_command_argument(1, arg); read (arg, *) v0; v1 = v0
  end if
  do v = v0, v1
    call zero_out(s, nx, ny, nz)
    do r = 1, 50
      call run(v)
    end do
    t0 = omp_get_wtime()
    do r = 1, nrep
      call run(v)
    end do
    t(v) = 1d6*(omp_get_wtime() - t0)/nrep
    ok(v) = check(s)
  end do
  print '(a,i4,a,4(2x,a,f8.2,a,l1))', ' M=', {m}, ' mapped; us/launch:', &
        (trim(nm(v)), t(v), ' ok=', ok(v), v = v0, v1)
contains
  subroutine run(v)
    integer, intent(in) :: v
    select case (v)
    case (1); call k_dt(s, nx, ny, nz)
    case (2); call k_es(nx, ny, nz, s%out, s%f000, s%{last})
    case (3); call k_ptr(s, nx, ny, nz)
    case (4); call k_assoc(s, nx, ny, nz)
    end select
  end subroutine
end program
"""
open(os.path.join(out_dir, f"dc_launch_probe_{m}.f90"), "w").write(L)
