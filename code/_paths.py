# -*- coding: utf-8 -*-
"""Locate the analysis inputs without hard-coding an absolute path.

Every script in this directory imports this module and builds its file paths
from it, so the same code runs in the author's working tree and in the
distributed data package, which uses different folder names.

Root resolution order:

1. the ``INDEL_AUDIT_ROOT`` environment variable, if it holds the data;
2. the script's own directory and each of its ancestors, nearest first, that
   contains one of the known results folders.

Within the root, the results folder is whichever of ``results_v2``,
``01_逐位点分类数据`` or ``03_数据`` actually holds the classification table.
"""
import os

_HERE = os.path.dirname(os.path.abspath(__file__))

_RESULT_DIRS = ("results_v2", "data", "01_逐位点分类数据", "03_数据")


def _has_results(d):
    """True if d contains a results folder holding the classification table."""
    for name in _RESULT_DIRS:
        sub = os.path.join(d, name)
        if not os.path.isdir(sub):
            continue
        try:
            entries = os.listdir(sub)
        except OSError:
            continue
        if any(e.startswith("per_site_classification") for e in entries):
            return True
    return False


def root():
    """Directory that contains the results folder (and usually the code)."""
    env = os.environ.get("INDEL_AUDIT_ROOT")
    if env and os.path.isdir(env) and _has_results(env):
        return env

    cur = _HERE
    for _ in range(6):
        if _has_results(cur):
            return cur
        parent = os.path.dirname(cur)
        if parent == cur:
            break
        cur = parent
    return _HERE


def results():
    """The folder that holds per_site_classification_*.csv."""
    r = root()
    for name in _RESULT_DIRS:
        sub = os.path.join(r, name)
        if not os.path.isdir(sub):
            continue
        try:
            if any(e.startswith("per_site_classification") for e in os.listdir(sub)):
                return sub
        except OSError:
            pass
    return os.path.join(r, "results_v2")


def find(name, extra=()):
    """Locate a single file by searching the root and the usual subfolders."""
    r = root()
    for cand in (os.path.join(r, name), os.path.join(results(), name),
                 *(os.path.join(r, e, name) for e in extra)):
        if os.path.exists(cand):
            return cand
    return os.path.join(r, name)


def p(*parts):
    """Join path parts onto the resolved root."""
    return os.path.join(root(), *parts)
