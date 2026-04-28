"""Codon table, translation, and mutation classification.

Used by the mutation analysis tab to classify SNVs as
synonymous, missense, or nonsense.
"""
from typing import List, Optional

CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}

AA_NAMES = {
    'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
    'E': 'Glu', 'Q': 'Gln', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
    'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
    'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
    '*': 'Stop',
}


def translate(sequence: str, frame: int = 0) -> str:
    """Translate DNA to amino acid sequence in given reading frame."""
    protein = []
    for i in range(frame, len(sequence) - 2, 3):
        codon = sequence[i:i + 3]
        aa = CODON_TABLE.get(codon, 'X')
        protein.append(aa)
    return ''.join(protein)


def find_orfs(sequence: str, min_length: int = 30) -> List[dict]:
    """Find all ORFs in all 6 reading frames.
    Returns list of {frame, start, end, length, protein}.
    min_length is in codons.
    """
    orfs = []

    def _scan_strand(seq, strand_label):
        for frame in range(3):
            i = frame
            while i < len(seq) - 2:
                codon = seq[i:i + 3]
                if codon == 'ATG':
                    # Found start, scan for stop
                    start = i
                    j = i + 3
                    while j < len(seq) - 2:
                        c = seq[j:j + 3]
                        if c in ('TAA', 'TAG', 'TGA'):
                            end = j + 3
                            length_codons = (end - start) // 3
                            if length_codons >= min_length:
                                prot = translate(seq[start:end])
                                orfs.append({
                                    'frame': f"{strand_label}{frame + 1}",
                                    'start': start,
                                    'end': end,
                                    'length_codons': length_codons,
                                    'length_bp': end - start,
                                    'protein': prot,
                                })
                            i = j + 3
                            break
                        j += 3
                    else:
                        i += 3
                        continue
                    continue
                i += 3

    _scan_strand(sequence, '+')
    # Reverse complement
    comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
    rc = ''.join(comp.get(b, 'N') for b in reversed(sequence))
    _scan_strand(rc, '-')

    return orfs


def classify_snv(ref_codon: str, mut_codon: str) -> str:
    """Classify a single nucleotide variant.
    Returns: synonymous, missense, nonsense, or unknown.
    """
    ref_aa = CODON_TABLE.get(ref_codon)
    mut_aa = CODON_TABLE.get(mut_codon)
    if ref_aa is None or mut_aa is None:
        return "unknown"
    if ref_aa == mut_aa:
        return "synonymous"
    if mut_aa == '*':
        return "nonsense"
    return "missense"
