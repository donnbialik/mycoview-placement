"""Tests never fetch from GenBank or iNaturalist: the on-the-fly reference set (ondemand.py) is switched off,
so a sequence with no curated tree gets the broad tree from NCBI's set (local) when the programs are installed, else
the orientation-only result. tests/test_ondemand.py tests the
on-the-fly steps with records made up in the test."""
import os

os.environ.setdefault("MYCOVIEW_NO_FETCH", "1")
