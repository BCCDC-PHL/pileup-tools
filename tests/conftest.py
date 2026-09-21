"""Importing pileup_tools pulls in pileup_generator, which needs pysam; the
mixture detector does not, so a stub keeps these tests runnable without it."""
import sys
import types

sys.modules.setdefault('pysam', types.ModuleType('pysam'))
