"""Unit tests for the ACC->OpenMP translator's loop-clause handling.

Run with: pytest tools/test_acc_to_omp.py

Focus: OpenACC-only loop-mapping clauses (gang/vector/worker/num_gangs/
vector_length/...) must be dropped from the converted loop directive — they are
invalid on the OpenMP combined-loop construct (GPU `target teams distribute
parallel do`, host `parallel do`).  Regression guard for the ifx #5082 the
naive head-swap produced (`!$omp target teams distribute parallel do gang
vector`).
"""
import importlib.util
import pathlib
from collections import Counter

_SPEC = importlib.util.spec_from_file_location(
    "acc_to_omp", pathlib.Path(__file__).parent / "acc_to_omp.py")
acc_to_omp = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(acc_to_omp)


def _xform(line, target):
    return "".join(acc_to_omp.transform_block(
        [line], Counter(), [], pathlib.Path("t.F90"), 1, target))


def test_gang_vector_dropped_gpu():
    out = _xform("      !$acc parallel loop gang vector\n", "gpu")
    assert "!$omp target teams distribute parallel do" in out
    assert "gang" not in out and "vector" not in out


def test_gang_vector_dropped_cpu():
    out = _xform("      !$acc parallel loop gang vector\n", "cpu")
    assert "!$omp parallel do" in out
    assert "gang" not in out and "vector" not in out


def test_paren_loop_clauses_dropped():
    out = _xform("      !$acc parallel loop gang vector_length(128) num_gangs(8)\n", "gpu")
    assert "vector_length" not in out and "num_gangs" not in out and "gang" not in out
    assert "!$omp target teams distribute parallel do" in out


def test_collapse_and_reduction_preserved():
    out = _xform("      !$acc parallel loop collapse(2) reduction(+:rr)\n", "gpu")
    assert "collapse(2)" in out
    assert "reduction(+:rr)" in out


def test_bare_keyword_inside_paren_not_stripped():
    # A variable named like an ACC loop keyword inside another clause's parens
    # (paren depth > 0) must survive.
    joined, _ = acc_to_omp.strip_acc_loop_clauses(
        "!$omp target teams distribute parallel do reduction(max:gang) private(vector)")
    assert "reduction(max:gang)" in joined
    assert "private(vector)" in joined


def test_present_still_stripped_with_gang():
    out = _xform("      !$acc parallel loop present(ms) gang vector\n", "gpu")
    assert "present(" not in out
    assert "gang" not in out and "vector" not in out


def test_async_parallel_loop_left_untranslated():
    # OpenACC async() queues have no OpenMP-target equivalent; a `parallel loop`
    # carrying async(...) must be left as inert `!$acc` (compiles + runs
    # synchronously under an OMP compiler), NOT head-swapped to an `!$omp`
    # construct with an invalid `async` clause. Both targets.
    src = "      !$acc parallel loop collapse(2) reduction(+:rr) async(cg_q)\n"
    for target in ("gpu", "cpu"):
        out = _xform(src, target)
        assert "!$omp" not in out
        assert "async(cg_q)" in out and out.lstrip().startswith("!$acc")


def test_async_kernels_still_dropped():
    # The `!$acc kernels async(...)` CUDA-graph wrapper stays neutralised by the
    # earlier graph-wrapper drop — the async-skip must not resurrect it.
    out = _xform("         !$acc kernels async(cg_q)\n", "gpu")
    assert "!$acc" not in out and "!$omp" not in out
    assert "dropped CUDA-graph wrapper" in out


def test_duplicate_declare_target_deduped(tmp_path):
    # Source carries `!$acc routine seq` (OpenACC build) AND a hand-written
    # `!$omp declare target` (direct OpenMP build of main). Converting the
    # former must NOT leave two declare targets (ifx #8682).
    src = ("   pure subroutine rescale(x)\n"
           "      !$acc routine seq\n"
           "      !$omp declare target\n"
           "      !! a docstring between, must not break the dedup\n"
           "      real :: x\n"
           "   end subroutine rescale\n")
    p = tmp_path / "m.F90"
    p.write_text(src)
    acc_to_omp.process_file(p, True, Counter(), [], "gpu")
    out = p.read_text()
    assert out.count("!$omp declare target") == 1
    assert "!$acc routine seq" not in out


def test_declare_targets_in_separate_procedures_kept(tmp_path):
    # Two different procedures each get one declare target — the run must reset
    # at the procedure boundary, so BOTH survive.
    src = ("   pure subroutine a(x)\n"
           "      !$acc routine seq\n"
           "      real :: x\n"
           "   end subroutine a\n"
           "   pure subroutine b(y)\n"
           "      !$acc routine seq\n"
           "      real :: y\n"
           "   end subroutine b\n")
    p = tmp_path / "m.F90"
    p.write_text(src)
    acc_to_omp.process_file(p, True, Counter(), [], "gpu")
    out = p.read_text()
    assert out.count("!$omp declare target") == 2


def test_continued_present_only_data_region_dropped(tmp_path):
    # An `!$acc data` whose every clause is `present(...)` on `&`-continued lines
    # must vanish with its end, like the one-line form.  It used to come out as
    # `!$omp target data &` / `!$omp&`: no clauses, invalid OpenMP (nagfor).
    src = ("      !$acc data present(a, b) &\n"
           "      !$acc& present(c) &\n"
           "      !$acc& present(d)\n"
           "      a = 1\n"
           "      !$acc end data\n")
    p = tmp_path / "m.F90"
    p.write_text(src)
    acc_to_omp.process_file(p, True, Counter(), [], "gpu")
    out = p.read_text()
    assert "!$omp" not in out
    assert out.count("dropped clause-less") == 2
    assert "      a = 1\n" in out


def test_continued_mixed_data_region_keeps_map():
    # Only the present() clauses go; a real map on a continuation line stays,
    # and no sentinel-only or `&`-dangling line is left behind.
    block = ["      !$acc data present(a) &\n",
             "      !$acc& copyin(b) &\n",
             "      !$acc& present(c)\n"]
    out = "".join(acc_to_omp.transform_block(
        block, Counter(), [], pathlib.Path("t.F90"), 1, "gpu"))
    assert "map(to: b)" in out.replace("map(to:b)", "map(to: b)")
    assert "present" not in out
    lines = out.splitlines()
    assert not lines[-1].rstrip().endswith("&")
    assert all(l.strip() not in ("!$omp", "!$omp&", "!$omp& &") for l in lines)


def _translate_tree(files, target="gpu"):
    """Translate {name: source} in memory, then run the tree-wide de-pure
    pass; return ({name: text}, warnings)."""
    texts, warnings, stats = {}, [], Counter()
    for name, src in files.items():
        lines = src.splitlines(keepends=True)
        out = []
        i = 0
        while i < len(lines):
            if acc_to_omp.ACC_DIR.match(lines[i]):
                block, last = acc_to_omp.collect_block(lines, i, "acc")
                out.extend(acc_to_omp.transform_block(
                    block, stats, warnings, pathlib.Path(name), i + 1, target))
                i = last + 1
            else:
                out.append(lines[i])
                i += 1
        out, _ = acc_to_omp.drop_bare_target_data(out)
        texts[pathlib.Path(name)] = out
    acc_to_omp.depure_pass(texts, stats, warnings)
    return {str(p): "".join(v) for p, v in texts.items()}, warnings


_KERNEL = ("module k\n"
           "contains\n"
           "   pure subroutine kern(n, ws)\n"
           "      integer, intent(in) :: n\n"
           "      real, intent(inout) :: ws(n)\n"
           "      integer :: i\n"
           "      !$acc data {clause}(ws)\n"
           "      do concurrent(i=1:n)\n"
           "         ws(i) = 0.0\n"
           "      end do\n"
           "      !$acc end data\n"
           "   end subroutine kern\n"
           "   pure subroutine outer(n, ws)\n"
           "      integer, intent(in) :: n\n"
           "      real, intent(inout) :: ws(n)\n"
           "      call kern(n, ws)\n"
           "   end subroutine outer\n"
           "   pure elemental real function unrelated(x)\n"
           "      real, intent(in) :: x\n"
           "      unrelated = x\n"
           "   end function unrelated\n"
           "end module k\n")


def test_pure_dropped_where_target_data_lands():
    # `!$acc data create` in a pure kernel becomes `!$omp target data`, which
    # gfortran refuses in a pure procedure: the kernel and its pure caller
    # lose `pure`, an unrelated pure procedure keeps it.
    out, warnings = _translate_tree({"k.F90": _KERNEL.format(clause="create")})
    text = out["k.F90"]
    assert "!$omp target data map(alloc: ws)" in text.replace("alloc:ws", "alloc: ws")
    assert "   subroutine kern(n, ws)\n" in text
    assert "   subroutine outer(n, ws)\n" in text
    assert "pure elemental real function unrelated" in text
    assert text.count("dropped pure") == 2
    assert not warnings


def test_pure_kept_when_present_drops_the_region():
    # `present` translates to nothing, so the kernel stays pure.
    out, _ = _translate_tree({"k.F90": _KERNEL.format(clause="present")})
    text = out["k.F90"]
    assert "!$omp target data" not in text
    assert "pure subroutine kern" in text and "pure subroutine outer" in text
    assert "dropped pure" not in text


def test_pure_dropped_across_files_and_elemental_becomes_impure():
    lib = ("module a\n"
           "contains\n"
           "   elemental subroutine bump(x)\n"
           "      real, intent(inout) :: x\n"
           "      !$acc update device(x)\n"
           "   end subroutine bump\n"
           "end module a\n")
    user = ("module b\n"
            "contains\n"
            "   pure subroutine use_it(x)\n"
            "      real, intent(inout) :: x\n"
            "      call bump(x)\n"
            "   end subroutine use_it\n"
            "end module b\n")
    out, _ = _translate_tree({"a.F90": lib, "b.F90": user})
    assert "   impure elemental subroutine bump(x)\n" in out["a.F90"]
    assert "   subroutine use_it(x)\n" in out["b.F90"]


def test_declare_target_alone_keeps_pure():
    src = ("module c\n"
           "contains\n"
           "   pure real function f(x)\n"
           "      !$acc routine seq\n"
           "      real, intent(in) :: x\n"
           "      f = x\n"
           "   end function f\n"
           "end module c\n")
    out, _ = _translate_tree({"c.F90": src})
    assert "pure real function f(x)" in out["c.F90"]


def test_depured_call_inside_do_concurrent_warns():
    src = _KERNEL.format(clause="create").replace(
        "      call kern(n, ws)\n",
        "      integer :: j\n"
        "      do concurrent(j=1:n)\n"
        "         call kern(n, ws)\n"
        "      end do\n")
    _, warnings = _translate_tree({"k.F90": src})
    assert any("inside a do concurrent" in w and "kern" in w for w in warnings)
