"""Multi-format DNA sequence parser.

Supports FASTA, FASTQ, GenBank, and plain text ATCG sequences.
Includes safeguards for large scientific datasets:
- Sequence count limit (default 500)
- Per-sequence length cap (default 2,000,000 bp)
"""
import re
from dataclasses import dataclass
from typing import List, Optional, Tuple

# ---------- Safety limits ----------
MAX_SEQUENCES = 500
MAX_SEQ_LENGTH = 2_000_000  # 2 Mbp per sequence


@dataclass
class SeqRecord:
    """A simple DNA sequence record."""
    id: str
    name: str
    sequence: str
    description: str = ""
    quality: Optional[str] = None


@dataclass
class ParseResult:
    """Parse result with metadata about limits."""
    records: List[SeqRecord]
    total_found: int = 0
    truncated_seqs: int = 0
    limit_hit: bool = False


def clean_sequence(seq: str, max_len: int = MAX_SEQ_LENGTH) -> str:
    """Keep only valid DNA bases (A, T, C, G), uppercase, capped at max_len."""
    cleaned = re.sub(r'[^ATCG]', '', seq.upper())
    return cleaned[:max_len]


def _cap_sequence(seq: str) -> Tuple[str, bool]:
    """Clean + cap sequence, return (seq, was_truncated)."""
    cleaned = re.sub(r'[^ATCG]', '', seq.upper())
    if len(cleaned) > MAX_SEQ_LENGTH:
        return cleaned[:MAX_SEQ_LENGTH], True
    return cleaned, False


def parse_fasta(text: str) -> ParseResult:
    """Parse FASTA format with limits."""
    records: List[SeqRecord] = []
    total_found = 0
    truncated = 0
    current_id = ""
    current_desc = ""
    current_seq: List[str] = []

    def _flush():
        nonlocal total_found, truncated
        if current_seq:
            total_found += 1
            if len(records) < MAX_SEQUENCES:
                seq, was_trunc = _cap_sequence(''.join(current_seq))
                if was_trunc:
                    truncated += 1
                if seq:
                    records.append(SeqRecord(
                        id=current_id, name=current_id,
                        sequence=seq, description=current_desc
                    ))

    for line in text.split('\n'):
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            _flush()
            parts = line[1:].split(None, 1)
            current_id = parts[0] if parts else "unknown"
            current_desc = parts[1] if len(parts) > 1 else ""
            current_seq = []
        else:
            current_seq.append(line)
    _flush()

    return ParseResult(
        records=records,
        total_found=total_found,
        truncated_seqs=truncated,
        limit_hit=total_found > MAX_SEQUENCES,
    )


def parse_fastq(text: str) -> ParseResult:
    """Parse FASTQ format with limits."""
    records: List[SeqRecord] = []
    total_found = 0
    truncated = 0
    lines = text.split('\n')
    i = 0
    while i + 3 < len(lines):
        if lines[i].strip().startswith('@'):
            total_found += 1
            if len(records) < MAX_SEQUENCES:
                header = lines[i].strip()[1:]
                parts = header.split(None, 1)
                seq_id = parts[0] if parts else "unknown"
                desc = parts[1] if len(parts) > 1 else ""
                seq, was_trunc = _cap_sequence(lines[i + 1].strip())
                if was_trunc:
                    truncated += 1
                quality = lines[i + 3].strip() if i + 3 < len(lines) else ""
                if seq:
                    records.append(SeqRecord(
                        id=seq_id, name=seq_id,
                        sequence=seq, description=desc,
                        quality=quality
                    ))
            i += 4
        else:
            i += 1

    return ParseResult(
        records=records,
        total_found=total_found,
        truncated_seqs=truncated,
        limit_hit=total_found > MAX_SEQUENCES,
    )


def parse_genbank(text: str) -> ParseResult:
    """Parse GenBank format (simplified) with limits."""
    records: List[SeqRecord] = []
    total_found = 0
    truncated = 0
    entries = re.split(r'^//$', text, flags=re.MULTILINE)

    for entry in entries:
        if not entry.strip():
            continue

        locus_match = re.search(r'^LOCUS\s+(\S+)', entry, re.MULTILINE)
        if not locus_match:
            continue

        total_found += 1
        if len(records) >= MAX_SEQUENCES:
            continue

        seq_id = locus_match.group(1)
        def_match = re.search(r'^DEFINITION\s+(.+?)(?=\n\S)', entry, re.MULTILINE | re.DOTALL)
        desc = def_match.group(1).strip().replace('\n', ' ') if def_match else ""

        origin_match = re.search(r'ORIGIN\s*\n(.*?)(?=//|\Z)', entry, re.DOTALL)
        if origin_match:
            seq_text = origin_match.group(1)
            raw = re.sub(r'[\d\s/]', '', seq_text)
            seq, was_trunc = _cap_sequence(raw)
            if was_trunc:
                truncated += 1
            if seq:
                records.append(SeqRecord(
                    id=seq_id, name=seq_id,
                    sequence=seq, description=desc
                ))

    return ParseResult(
        records=records,
        total_found=total_found,
        truncated_seqs=truncated,
        limit_hit=total_found > MAX_SEQUENCES,
    )


def parse_plain_text(text: str) -> ParseResult:
    """Parse plain text sequences (one per line or single block)."""
    records: List[SeqRecord] = []
    total_found = 0
    truncated = 0

    for i, line in enumerate(text.split('\n')):
        line = line.strip()
        if not line:
            continue
        total_found += 1
        if len(records) >= MAX_SEQUENCES:
            continue
        seq, was_trunc = _cap_sequence(line)
        if was_trunc:
            truncated += 1
        if seq:
            records.append(SeqRecord(
                id=f"seq_{i + 1}", name=f"seq_{i + 1}",
                sequence=seq
            ))

    return ParseResult(
        records=records,
        total_found=total_found,
        truncated_seqs=truncated,
        limit_hit=total_found > MAX_SEQUENCES,
    )


def detect_and_parse(text: str) -> ParseResult:
    """Auto-detect format and parse sequences with safety limits."""
    text = text.strip()
    if not text:
        return ParseResult(records=[])

    if text.startswith('>'):
        return parse_fasta(text)
    elif text.startswith('@'):
        lines = text.split('\n')
        if len(lines) >= 4 and lines[2].strip().startswith('+'):
            return parse_fastq(text)
    elif text.startswith('LOCUS'):
        return parse_genbank(text)

    return parse_plain_text(text)
