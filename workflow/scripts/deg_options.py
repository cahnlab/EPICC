"""Differential expression settings for the edgeR scripts.

`deg_options` sets how RNA-seq DEGs are called (R_call_DEGs.R);
`srna_deg_options` sets the same keys for differential sRNA clusters
(R_call_srna_DEGs.R), and every key it leaves out follows `deg_options`, so
by default both analyses use one test and one set of cutoffs.

    test         qlf (default) | treat | exact
                   qlf:   glmQLFit + glmQLFTest, then |log2FC| >= min_log2fc
                   treat: glmQLFit + glmTreat against min_log2fc, so the FDR
                          already accounts for the fold-change cutoff
                   exact: exactTest with classic dispersions
    fdr          BH-adjusted p-value cutoff (default 0.05)
    min_log2fc   minimum |log2 fold change| (default 1)
    prior_count  prior count for the shrunk log2FC on volcano x axes
                 (edgeR predFC; default 2). Tables keep the tested logFC.
"""

import math

DEG_TESTS = ("qlf", "treat", "exact")
DEG_DEFAULTS = {"test": "qlf", "fdr": 0.05, "min_log2fc": 1.0, "prior_count": 2.0}


def _block(config, key):
    block = config.get(key)
    if block is None:
        return {}
    if not isinstance(block, dict):
        raise ValueError(f"{key} must be a mapping of {', '.join(DEG_DEFAULTS)}, "
                         f"got {type(block).__name__}")
    unknown = sorted(set(block) - set(DEG_DEFAULTS))
    if unknown:
        raise ValueError(f"{key}: unknown key(s) {', '.join(map(str, unknown))}; "
                         f"known keys are {', '.join(DEG_DEFAULTS)}")
    return {k: v for k, v in block.items() if v is not None}


def _checked(settings, key):
    test = str(settings["test"]).lower()
    if test not in DEG_TESTS:
        raise ValueError(f"{key}.test must be one of {', '.join(DEG_TESTS)}, "
                         f"got {settings['test']!r}")
    out: dict = {"test": test}
    for name, low, low_ok in (("fdr", 0, False), ("min_log2fc", 0, True),
                              ("prior_count", 0, False)):
        val = settings[name]
        if isinstance(val, bool):
            raise ValueError(f"{key}.{name} must be a number, got {val!r}")
        try:
            num = float(val)
        except (TypeError, ValueError):
            raise ValueError(f"{key}.{name} must be a number, got {val!r}") from None
        if not math.isfinite(num):
            raise ValueError(f"{key}.{name} must be a number, got {val!r}")
        if num < low or (num == low and not low_ok):
            raise ValueError(f"{key}.{name} must be {'>=' if low_ok else '>'} {low}, got {val!r}")
        if name == "fdr" and num > 1:
            raise ValueError(f"{key}.fdr must be at most 1, got {val!r}")
        out[name] = num
    return out


def deg_settings(config, kind="RNA"):
    """Effective settings for kind 'RNA' or 'sRNA'. Raises ValueError."""
    rna = {**DEG_DEFAULTS, **_block(config, "deg_options")}
    if kind == "RNA":
        return _checked(rna, "deg_options")
    if kind == "sRNA":
        return _checked({**rna, **_block(config, "srna_deg_options")}, "srna_deg_options")
    raise ValueError(f"unknown DEG kind {kind!r}")


def deg_args(settings):
    """The settings as the edgeR scripts' trailing arguments, in their order."""
    return [settings["test"], repr(settings["fdr"]), repr(settings["min_log2fc"]),
            repr(settings["prior_count"])]
