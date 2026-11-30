"""Running the repeat finder over records, whatever produced them.

This is the whole of the calling step, and it is deliberately small. It takes
:class:`trcore.io.SeqRecord` objects and yields :class:`RepeatCall` objects; it
opens no files, knows no formats, and never asks where a record came from. A
VCF insertion and a bacterial contig reach it as the same thing, which is the
point -- ``pytrf.ATRFinder`` only ever wanted a name and a string.

What the finder returns is in *its* conventions, and they are converted here,
once: ``repeat.start`` is 1-based inclusive, and ``repeat.identity`` is a
percentage. Everything downstream of this module sees 0-based half-open offsets
and a purity in ``0..1``. The coordinate half of that goes through
:func:`trcore.coords.to_internal`, the same call ``trcore.io.vcf`` makes on a
VCF ``POS`` -- a second 1-based source converted by a second hand-written ``-
1`` is exactly the drift that module exists to prevent.

The motif is reduced the same way, through
:func:`trcore.motifs.primitive_unit`. ``ATRFinder`` reports the unit it happened
to seed on, which is sometimes a whole-number power of the real one: a 32 bp
poly-G comes back as ``GGGG``, and a ``GT`` dinucleotide tract as ``GTGT``. Rare
-- 25 of the 18166 calls in a scan of this repository's insertion sequences --
and wrong in three places at once when it happens. ``motif_length`` is a
multiple of the period, so ``--drop-motif-sizes 1`` does not drop a homopolymer
reported as ``GGGG``; ``rep_units`` is divided down by that same multiple; and
``novelty`` and ``strchive`` both key the call through
:func:`trcore.motifs.canonical_motif`, which reduces to the primitive unit --
so the table said ``GGGG`` about the very call they had already agreed was
``G``. Reducing here is safe in a way a general rewrite would not be: it fires
only when the reported motif is exactly ``unit * k``, and such a motif is a
repeat of ``unit`` by definition.

A call's offsets are measured inside the record it was found in. Turning them
into a reference interval is :meth:`trcore.io.Origin.locate`'s job and only
succeeds for a genomic record -- see :mod:`trcore.io.records` for why an
insertion has no interval to give.

Which bases a call may be made of is decided here, once, whatever the source:

* Case carries no meaning. Soft-masked lower-case bases are real bases and the
  sequence is upper-cased before it is scanned.
* ``X`` means the input is masked (a Kraken2-style low-complexity mask writes
  runs of ``X``) and is not a genome. A record containing any ``X`` raises
  :class:`MaskedInputError`, naming the record and the count; nothing is
  scanned. There is no option to continue past it, because the finder reports an
  ``X`` run as a single-base repeat.
* Any other base outside ``ACGT`` -- ``N`` or an IUPAC ambiguity code, which
  draft assemblies carry legitimately -- does not fail the run. A call whose
  tract contains one is dropped, so a run of ``N`` is never reported as a
  repeat, and the drop is counted in :attr:`FindStats.dropped_non_acgt_tract`.

The tract is what the call spans, ``sequence[start:end]``. This step emits no
flanks or anchors, so there is no flank rule to apply here.
"""

from __future__ import annotations

import os
import re
import sys
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass

from intruder.trcore.coords import to_internal
from intruder.trcore.io import Origin, SeqRecord
from intruder.trcore.motifs import primitive_unit

from .params import FinderParams

_ACGT_ONLY = re.compile(r"[ACGT]*")


class MaskedInputError(ValueError):
    """A record contains ``X``: the sequence is masked and cannot be scanned."""


@dataclass
class FindStats:
    """What the finder discarded, accumulated across the records it was given.

    Pass one instance to :func:`find_in_record` or :func:`find_repeats` and read
    it after the calls have been consumed; :func:`find_repeats` is lazy, so the
    counts are only complete once it is exhausted.
    """

    #: Calls dropped because the tract held a base outside ``ACGT`` (``N``, IUPAC).
    dropped_non_acgt_tract: int = 0


#: pytrf reports ``repeat.start`` 1-based inclusive, as a VCF reports POS.
_PYTRF_COORD_BASE = 1


@dataclass(frozen=True)
class RepeatCall:
    """One tandem repeat, with offsets measured inside the record holding it.

    The record's sequence is deliberately not carried. A genome scan holds one
    contig at a time but can emit tens of thousands of calls from it, and
    attaching the string to each would pin megabytes per call; the origin is
    enough to say where the call sits, and anything needing the bases again
    (flank features, for instance) re-reads them from the source.
    """

    name: str
    origin: Origin
    start: int          # 0-based half-open, within the record
    end: int
    motif: str
    purity: float       # 0..1

    @property
    def motif_length(self) -> int:
        return len(self.motif)

    @property
    def rep_length(self) -> int:
        return self.end - self.start

    @property
    def rep_units(self) -> int:
        """Whole copies of the motif spanned, floored, as stage 01 has always reported it."""
        return self.rep_length // self.motif_length if self.motif else 0

    def locate(self) -> tuple[str, int, int] | None:
        """The reference interval this call sits on, or ``None`` inside an insertion."""
        return self.origin.locate(self.start, self.end)


def find_in_record(record: SeqRecord, params: FinderParams,
                   stats: FindStats | None = None) -> list[RepeatCall]:
    """Every repeat in one record, as a list.

    The sequence is upper-cased first. A record containing ``X`` raises
    :class:`MaskedInputError`; a call whose tract contains any other non-ACGT
    base is dropped and counted in ``stats.dropped_non_acgt_tract``.

    Returned eagerly rather than streamed because a caller that needs the
    record's own context -- the VCF writer needs the variant's genotypes to fan
    a call out across samples -- has to hold the calls and the source together
    anyway, and scanning once per record rather than once per sample is exactly
    the saving that motivates one record per insertion.
    """
    finder = _import_pytrf()
    sequence = record.sequence.upper()
    masked = sequence.count("X")
    if masked:
        raise MaskedInputError(
            f"record {record.name!r} contains {masked} 'X' character(s): the input is "
            f"masked (for example a Kraken2 low-complexity library) and cannot be "
            f"searched for repeats; use the unmasked sequence")
    with _quiet(params.quiet):
        found = list(finder.ATRFinder(record.name, sequence, **params.as_kwargs()))
    kept = []
    for repeat in found:
        if not _ACGT_ONLY.fullmatch(sequence, repeat.start - _PYTRF_COORD_BASE, repeat.end):
            if stats is not None:
                stats.dropped_non_acgt_tract += 1
            continue
        kept.append(repeat)
    return [
        RepeatCall(
            name=record.name,
            origin=record.origin,
            start=to_internal(repeat.start, _PYTRF_COORD_BASE),
            end=repeat.end,                     # 1-based inclusive end == 0-based exclusive
            motif=primitive_unit(repeat.motif),
            purity=float(repeat.identity) / 100,
        )
        for repeat in kept
    ]


def find_repeats(records: Iterable[SeqRecord], params: FinderParams,
                 stats: FindStats | None = None) -> Iterator[RepeatCall]:
    """Every repeat in every record, streamed; see :func:`find_in_record` for the base rules."""
    for record in records:
        yield from find_in_record(record, params, stats)


@contextmanager
def _quiet(enabled: bool):
    """Redirect fds 1 and 2 to devnull while the finder runs.

    pytrf writes directly to the C-level descriptors, so a Python-level
    redirect does not reach it. The cost is that *everything* written while it
    is in force disappears, including a genuine failure -- tolerable around a
    short insertion, much less so around a multi-megabyte contig scan, which is
    why ``--finder-errors`` turns it off and why the suppression is scoped to
    one record rather than wrapped around the whole run.
    """
    if not enabled:
        yield
        return

    sys.stdout.flush()
    sys.stderr.flush()
    saved = (os.dup(1), os.dup(2))
    devnull = os.open(os.devnull, os.O_WRONLY)
    try:
        os.dup2(devnull, 1)
        os.dup2(devnull, 2)
        os.close(devnull)
        yield
    finally:
        sys.stdout.flush()
        sys.stderr.flush()
        os.dup2(saved[0], 1)
        os.dup2(saved[1], 2)
        os.close(saved[0])
        os.close(saved[1])


def _import_pytrf():
    """Import pytrf, or explain which extra supplies it."""
    try:
        import pytrf
    except ImportError as exc:                              # pragma: no cover - import guard
        raise ImportError(
            "finding repeats needs pytrf, which is not installed by default.\n"
            "  in this repo:  pixi run -e pipeline <your command>\n"
            "  to add it:     pixi add --feature trf pytrf\n"
            "  installed:     pip install 'intruder[trf]'"
        ) from exc
    return pytrf
