"""SpatialMetabBench: a reusable benchmark for transcriptome-based spatial metabolite prediction, scored against
mass-spectrometry imaging with the benchmark-v2.0 harness."""
__version__ = "0.2.0"
from .bundle import Bundle, load_bundle
from .evaluate import evaluate, leaderboard, EvaluationResult
from . import baselines, predictions, adapters, stats_v3

__all__ = ["Bundle", "load_bundle", "evaluate", "leaderboard", "EvaluationResult", "baselines", "predictions", "adapters", "__version__"]
