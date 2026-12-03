"""Vendored benchmark-v2.0 harness.

``metrics.py`` is a byte-identical copy of the canonical ``code/benchmark/bm_metrics.py`` (sha256 checked in
``tests/test_metrics.py``). ``common.py``, ``within.py``, ``pooling.py`` and ``stats_v2.py`` contain the canonical functions of
``bm_common.py``, ``run_within.py``, ``summarise.py``, ``step7_random_msr.py``, ``step7_report.py``, ``posthoc/ph_baseline.py``,
``stats_v2/sv_common.py`` and ``stats_v2/sv_robustness.py`` with their bodies unchanged; only file-system access to the
canonical project tree was replaced by in-memory arguments read from a bundle. Do not edit these files: the exact
reproduction tests in ``tests/test_reproduce_canonical.py`` depend on them.
"""
