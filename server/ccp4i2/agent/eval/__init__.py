"""Evaluating, and improving, the material that lets an agent drive CCP4i2.

The loop (docs/agent-evaluation.md, section 7): a corpus of scenarios is
run by agents of different strengths through the MCP facade against a
scratch server; each run is graded against what is known about the
structure; the friction in every transcript is classified; a supervisor
reads the failures in bulk and proposes changes to the judgement files, the
facade, or the validity checks; decisions worth keeping are snapshotted as
fixtures so they cannot regress unnoticed.

    python -m ccp4i2.agent.eval --help

Everything here is CCP4-free (stdlib, PyYAML, the ``mcp`` client). Only the
scratch server it starts needs ccp4-python.
"""
