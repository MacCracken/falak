"""The bits gate's models (ADR 008): falak's binary64 formulas, every + − × ÷ √ IEEE-rounded and every transcendental correctly
rounded. Each is 1.1.0's formula in its operation order, but for those the truth gate changed; `v110` keeps 1.1.0's form of
these, for the divergence register. model_check.py compares each function's literals and calls with the spec's.
"""
