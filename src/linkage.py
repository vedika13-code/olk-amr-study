"""Record linkage between the three local numbering schemes.

Clinical sheet     : Record ID 1-18
Antibiogram sheet  : record 1-60
Sequencing reports : C<n>.html

Rules (derived in LOG.md, Steps 2 and 4):
  * Sequencing C<n> = clinical record n for n <= 18 (confirmed by distinctive
    organisms in C4, C7, C14).
  * Antibiogram record 3 merges clinical patients 3 and 4, so for clinical 5-18
    the antibiogram record is one lower (clinical n -> antibiogram n-1).
  * Antibiogram record 18 matches no clinical or sequencing record.
  * From 19 onwards, sequencing C<n> = antibiogram record n (no clinical record).
"""


def antibiogram_for_sample(n: int):
    """Antibiogram record number for sequencing sample C<n> (or clinical record n)."""
    if n <= 2:
        return n
    if n in (3, 4):
        return 3          # merged record
    if n <= 18:
        return n - 1
    return n


def clinical_for_sample(n: int):
    """Clinical record number for sequencing sample C<n>, or None."""
    return n if n <= 18 else None


UNMATCHED_ANTIBIOGRAM_RECORDS = {18}


def sample_for_antibiogram_record(record: int, genus: str = ""):
    """(clinical record, sequencing sample) for an antibiogram record.

    Record 3 merges clinical patients 3 and 4; its isolates are split by organism:
    Streptococcus -> clinical 3 (culture: S. mitis), all others -> clinical 4.
    """
    if record in UNMATCHED_ANTIBIOGRAM_RECORDS:
        return None, None
    if record <= 2:
        return record, f"C{record}"
    if record == 3:
        n = 3 if genus == "Streptococcus" else 4
        return n, f"C{n}"
    if record <= 17:
        return record + 1, f"C{record + 1}"
    return None, f"C{record}"
