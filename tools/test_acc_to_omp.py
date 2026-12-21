"""Unit tests for the ACC->OpenMP translator's loop-clause handling.

Run with: python3 -m unittest tools/test_acc_to_omp.py   (standard library;
the pre-commit hook), or pytest tools/test_acc_to_omp.py.  The tests are plain
`test_*` functions; `load_tests` at the bottom hands them to unittest, giving a
`tmp_path` argument a fresh temporary directory as pytest's fixture does.

Focus: OpenACC-only loop-mapping clauses (gang/vector/worker/num_gangs/
vector_length/...) must be dropped from the converted loop directive — they are
invalid on the OpenMP combined-loop construct (GPU `target teams distribute
parallel do`, host `parallel do`).  Regression guard for the ifx #5082 the
naive head-swap produced (`!$omp target teams distribute parallel do gang
vector`).
"""
import importlib.util
import pathlib
import sys
from collections import Counter

# acc_to_omp.py imports its siblings (_parallel, _progress) by bare name.
# pytest puts this directory on sys.path; `python3 -m unittest` does not.
_TOOLS = str(pathlib.Path(__file__).resolve().parent)
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)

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


def test_exit_data_copyout_always_copies_back():
    out = _xform("      !$acc exit data copyout(this%a) delete(this%b)\n", "gpu")
    assert "!$omp target exit data map(always, from: this%a) map(delete: this%b)" in out


def test_enter_data_copyin_has_no_always():
    out = _xform("      !$acc enter data copyin(this%a)\n", "gpu")
    assert "map(to: this%a)" in out and "always" not in out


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


# --- calls that reach a de-pured procedure under another name ---------------
# Each caller below is pure and reaches `kern` (de-pured: it holds a
# `!$acc data create` -> `!$omp target data`) only through an alias, so the
# de-pure pass must resolve the alias to drop `pure` from the caller too.

_LIB = ("module k\n"
        "   implicit none\n"
        "   type :: ker_t\n"
        "      integer :: n = 0\n"
        "   contains\n"
        "      procedure, nopass :: run => kern\n"
        "      procedure, nopass :: kern_a => kern, safe_b => safe\n"
        "      generic :: go => kern_a, safe_b\n"
        "      procedure, nopass :: tidy => safe\n"
        "   end type ker_t\n"
        "   interface kern_g\n"
        "      module procedure kern, safe\n"
        "   end interface kern_g\n"
        "   interface safe_g\n"
        "      module procedure safe\n"
        "   end interface safe_g\n"
        "contains\n"
        "   pure subroutine kern(n, ws)\n"
        "      integer, intent(in) :: n\n"
        "      real, intent(inout) :: ws(n)\n"
        "      !$acc data create(ws)\n"
        "      ws = 0.0\n"
        "      !$acc end data\n"
        "   end subroutine kern\n"
        "   pure subroutine safe(n, ws, x)\n"
        "      integer, intent(in) :: n\n"
        "      real, intent(inout) :: ws(n)\n"
        "      real, intent(in) :: x\n"
        "      ws = x\n"
        "   end subroutine safe\n"
        "end module k\n")


def _caller(use, body, name="caller"):
    return ("module c\n"
            f"   {use}\n"
            "   implicit none\n"
            "contains\n"
            f"   pure subroutine {name}(n, ws, obj)\n"
            "      integer, intent(in) :: n\n"
            "      real, intent(inout) :: ws(n)\n"
            "      type(ker_t), intent(in) :: obj\n"
            f"      {body}\n"
            f"   end subroutine {name}\n"
            "end module c\n")


def _depured(use, body):
    out, _ = _translate_tree({"k.F90": _LIB, "c.F90": _caller(use, body)})
    return out


def test_pure_dropped_through_type_bound_binding():
    out = _depured("use k, only: ker_t", "call obj%run(n, ws)")
    assert "   subroutine caller(n, ws, obj)\n" in out["c.F90"]
    assert "calls a procedure that does" in out["c.F90"]
    # The binding's own implementation is the seed.
    assert "   subroutine kern(n, ws)\n" in out["k.F90"]
    assert "pure subroutine safe(" in out["k.F90"]


def test_pure_dropped_through_argless_type_bound_call():
    # `call obj%run` with no argument list has no `(` for the reference match.
    lib = _LIB.replace("   pure subroutine kern(n, ws)\n",
                       "   pure subroutine noarg()\n"
                       "      call kern(1, [0.0])\n"
                       "   end subroutine noarg\n"
                       "   pure subroutine kern(n, ws)\n").replace(
        "procedure, nopass :: tidy => safe\n",
        "procedure, nopass :: tidy => safe\n"
        "      procedure, nopass :: poke => noarg\n")
    out, _ = _translate_tree({"k.F90": lib,
                              "c.F90": _caller("use k, only: ker_t", "call obj%poke")})
    assert "   subroutine caller(n, ws, obj)\n" in out["c.F90"]


def test_pure_dropped_through_generic_interface():
    # `kern_g` may resolve to `kern` (impure) or `safe` (pure): ambiguous, so
    # the call is treated as impure.
    out = _depured("use k, only: ker_t, kern_g", "call kern_g(n, ws)")
    assert "   subroutine caller(n, ws, obj)\n" in out["c.F90"]


def test_pure_dropped_through_type_bound_generic():
    # generic `go` -> binding `kern_a` -> procedure `kern`.
    out = _depured("use k, only: ker_t", "call obj%go(n, ws)")
    assert "   subroutine caller(n, ws, obj)\n" in out["c.F90"]


def test_pure_dropped_through_use_rename():
    # Rename on a `&`-continued use statement, called by its local name.
    out = _depured("use k, only: ker_t, &\n      my_kern => kern",
                   "call my_kern(n, ws)")
    assert "   subroutine caller(n, ws, obj)\n" in out["c.F90"]


def test_pure_dropped_through_rename_of_generic():
    # Chains close: rename -> generic interface -> specific.
    out = _depured("use k, only: ker_t, g2 => kern_g", "call g2(n, ws)")
    assert "   subroutine caller(n, ws, obj)\n" in out["c.F90"]


def test_alias_to_pure_procedure_keeps_pure():
    # Bindings, generics and renames that reach only `safe` change nothing.
    for use, body in (("use k, only: ker_t", "call obj%tidy(n, ws, 1.0)"),
                      ("use k, only: ker_t, safe_g", "call safe_g(n, ws, 1.0)"),
                      ("use k, only: ker_t, s => safe", "call s(n, ws, 1.0)")):
        out = _depured(use, body)
        assert "   pure subroutine caller(n, ws, obj)\n" in out["c.F90"], body
        assert "dropped pure" not in out["c.F90"], body


def test_unrelated_pure_procedure_keeps_pure():
    src = _caller("use k, only: ker_t, my_kern => kern", "call my_kern(n, ws)")
    src = src.replace("end module c\n",
                      "   pure real function unrelated(x)\n"
                      "      real, intent(in) :: x\n"
                      "      unrelated = 2.0 * x\n"
                      "   end function unrelated\n"
                      "end module c\n")
    out, _ = _translate_tree({"k.F90": _LIB, "c.F90": src})
    assert "   subroutine caller(n, ws, obj)\n" in out["c.F90"]
    assert "   pure real function unrelated(x)\n" in out["c.F90"]
    assert out["c.F90"].count("dropped pure") == 1


def test_scan_aliases_forms():
    alias = acc_to_omp.resolve_aliases(acc_to_omp.scan_aliases(
        (_LIB + "module u\n   use k, only: a => kern_g, &\n      b => safe\n"
         "   type, extends(ker_t) :: kid_t\n   contains\n"
         "      procedure, nopass :: run => safe\n   end type kid_t\n"
         "end module u\n").splitlines(keepends=True)))
    assert alias["run"] == {"run", "kern", "safe"}      # overridden binding
    assert alias["go"] == {"go", "kern_a", "safe_b", "kern", "safe"}
    assert alias["kern_g"] == {"kern_g", "kern", "safe"}
    assert alias["a"] == {"a", "kern_g", "kern", "safe"}
    assert alias["b"] == {"b", "safe"}
    assert "ker_t" not in alias and "n" not in alias


# --- `#include`d procedure bodies (*.inc) ------------------------------------

_INC = ("! shared helper bodies, #include'd into a module's contains\n"
        "   pure subroutine inc_helper(n, ws)\n"
        "      !$acc routine seq\n"
        "      integer, intent(in) :: n\n"
        "      real, intent(inout) :: ws(n)\n"
        "      call kern(n, ws)\n"
        "   end subroutine inc_helper\n"
        "   pure real function inc_leaf(x)\n"
        "      !$acc routine seq\n"
        "      real, intent(in) :: x\n"
        "      inc_leaf = x\n"
        "   end function inc_leaf\n")


def test_walk_includes_inc_files(tmp_path):
    (tmp_path / "a.F90").write_text("")
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "h.inc").write_text("")
    found = {p.name for p in acc_to_omp.walk([tmp_path])}
    assert found == {"a.F90", "h.inc"}


def test_inc_translated_and_depured_in_place(tmp_path):
    # End to end through main(): the .inc's `!$acc routine seq` is translated
    # like inline code, and its pure helper that calls the de-pured `kern` loses
    # `pure` in the .inc itself; its pure leaf keeps it.
    import subprocess
    import sys
    (tmp_path / "k.F90").write_text(_LIB)
    inc = tmp_path / "h.inc"
    inc.write_text(_INC)
    tool = pathlib.Path(__file__).parent / "acc_to_omp.py"
    subprocess.run([sys.executable, str(tool), "--write", str(tmp_path)],
                   check=True, capture_output=True, text=True)
    out = inc.read_text()
    assert "!$acc" not in out
    assert out.count("!$omp declare target") == 2
    assert "   subroutine inc_helper(n, ws)\n" in out
    assert "dropped pure: calls a procedure that does" in out
    assert "   pure real function inc_leaf(x)\n" in out


# --- standard-library runner -----------------------------------------------
# `python3 -m unittest` collects through this hook (pytest ignores it), so the
# suite runs where pytest is not installed, as the pre-commit hook does.

_PARENT_SRC = """\
   subroutine foo_enter_data_impl(this)
      type(foo_t), intent(inout) :: this
      if (.not. this%is_init) return
      !$omp target enter data map(to: this%a, this%b)
      !$omp target enter data map(alloc: this%c)
   end subroutine foo_enter_data_impl
   subroutine foo_exit_data_impl(this)
      type(foo_t), intent(inout) :: this
      !$omp target exit data map(delete: this%a, this%b, this%c)
   end subroutine foo_exit_data_impl
   subroutine bar_enter_data_impl(this)
      type(bar_t), intent(inout) :: this
      !$omp target enter data map(to: this%a)
   end subroutine bar_enter_data_impl
"""


def test_map_parent_first_inserts_whole_map_and_release():
    out, n = acc_to_omp.map_parent_first(_PARENT_SRC.splitlines(keepends=True))
    text = "".join(out)
    assert n == 2
    lines = text.splitlines()
    guard = lines.index("      if (.not. this%is_init) return")
    whole = lines.index("      !$omp target enter data map(to: this)")
    first_member = next(i for i, l in enumerate(lines) if "map(to: this%a, this%b)" in l)
    assert guard < whole < first_member
    # Both directives are off on ifx (it maps allocatable components with the parent).
    assert lines[whole - 1] == "#ifndef __INTEL_LLVM_COMPILER" and lines[whole + 1] == "#endif"
    release = lines.index("      !$omp target exit data map(release: this)")
    assert lines[release - 1] == "#ifndef __INTEL_LLVM_COMPILER" and lines[release + 1] == "#endif"
    assert lines[release + 2].strip() == "end subroutine foo_exit_data_impl"


def test_map_parent_first_skips_single_member_map():
    out, _ = acc_to_omp.map_parent_first(_PARENT_SRC.splitlines(keepends=True))
    bar = "".join(out).split("subroutine bar_enter_data_impl")[1]
    assert "map(to: this)\n" not in bar


def test_map_parent_first_is_idempotent():
    once, _ = acc_to_omp.map_parent_first(_PARENT_SRC.splitlines(keepends=True))
    twice, n = acc_to_omp.map_parent_first(once)
    assert n == 0
    assert "".join(twice).count("map(release: this)") == 1


def load_tests(loader, standard_tests, pattern):
    import inspect
    import tempfile
    import unittest

    def case(fn):
        def run():
            if "tmp_path" in inspect.signature(fn).parameters:
                with tempfile.TemporaryDirectory() as d:
                    fn(pathlib.Path(d))
            else:
                fn()
        run.__name__ = run.__qualname__ = fn.__name__
        return unittest.FunctionTestCase(run, description=fn.__name__)

    suite = unittest.TestSuite()
    for name, obj in sorted(globals().items()):
        if name.startswith("test_") and inspect.isfunction(obj):
            suite.addTest(case(obj))
    return suite
