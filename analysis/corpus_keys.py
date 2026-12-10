"""CytoSig identifiers are UTF-8 and include spaces and non-ASCII dose/condition text."""
import gzip
from collections import Counter

def verified_header(archive, metadata_keys):
    with gzip.open(archive, "rt", encoding="utf-8", errors="strict") as stream:
        keys = stream.readline().rstrip("\r\n").split("\t")
    duplicate = [k for k, n in Counter(keys).items() if n > 1]
    required = list(metadata_keys)
    missing = set(required).difference(keys)
    if duplicate or len(required) != len(set(required)) or missing:
        raise ValueError(f"CytoSig contrast key mismatch: duplicate header={duplicate[:3]}, missing={sorted(missing)[:3]}, unique metadata={len(required)==len(set(required))}")
    return keys

