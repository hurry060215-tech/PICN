"""A non-ASCII contrast ID must survive header decoding on non-UTF-8 Windows."""
import gzip
from pathlib import Path
import importlib.util
import pytest

spec = importlib.util.spec_from_file_location("corpus_keys", Path(__file__).resolve().parents[1]/"analysis/corpus_keys.py")
keys = importlib.util.module_from_spec(spec)
spec.loader.exec_module(keys)

def test_unicode_header_preserves_keys_and_order(tmp_path):
    archive = tmp_path/"matrix.gz"
    originals = ["naïve B cells", "2.5\u2009ng/ml", "1 µg/ml"]
    with gzip.open(archive, "wt", encoding="utf-8") as stream:
        stream.write("\t".join(originals)+"\n")
    assert keys.verified_header(archive, originals[::-1]) == originals
    with pytest.raises(ValueError, match="mismatch"):
        keys.verified_header(archive, ["missing condition"])

