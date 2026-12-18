import os

_PKG_DIR = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("VSTR_EXAMPLES_DIR", os.path.join(_PKG_DIR, "examples"))
