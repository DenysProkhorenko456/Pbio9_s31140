import random

# Album number: s31140
# Date: 07-05-2026
# Description: Random DNA sequence generator with motif search, complement, transcription and translation additional features.


# standard codon table mapping DNA triplets to amino acids
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

def validate_positive_int(prompt: str, min_val: int = 1, max_val: int = 100_000) -> int:
    """Keeps asking until the user gives a valid integer in range."""
    while True:
        raw = input(prompt)
        try:
            value = int(raw)
        except ValueError:
            print("Error: value must be an integer in the range [1, 100000]")
            continue

        if not (min_val <= value <= max_val):
            print("Error: value must be an integer in the range [1, 100000]")
            continue

        return value

def validate_id(prompt: str) -> str:
    """Keeps asking until the user gives a non-empty ID with no whitespace."""
    while True:
        seq_id = input(prompt).strip()

        if not seq_id:
            print("Provide valid sequence id")
            continue

        if any(ch.isspace() for ch in seq_id):
            print("Sequence name cant contain whitespace")
            continue

        return seq_id

def generate_sequence(length: int) -> str:
    """Returns a random DNA sequence of the specified length."""
    return "".join(random.choices("ACGT", k=length))


def calculate_stats(sequence: str) -> dict:
    """Returns nucleotide percentages and GC content as a dict."""
    n = len(sequence)

    count_a = sequence.count("A")
    count_c = sequence.count("C")
    count_g = sequence.count("G")
    count_t = sequence.count("T")

    percent_a = round(count_a / n * 100, 2)
    percent_c = round(count_c / n * 100, 2)
    percent_g = round(count_g / n * 100, 2)
    percent_t = round(count_t / n * 100, 2)

    gc = round((count_g + count_c) / n * 100, 2)

    stats = {
        "A": percent_a,
        "C": percent_c,
        "G": percent_g,
        "T": percent_t,
        "GC": gc,
        "gc_ratio_A": gc
    }

    return stats

def insert_name(sequence: str, name: str) -> str:
    """Inserts name in lowercase at a random spot in the sequence."""
    position = random.randint(0, len(sequence))
    return sequence[:position] + name.lower() + sequence[position:]

def format_fasta(seq_id: str, description: str, sequence: str, line_width: int = 80) -> str:
    """Returns a valid FASTA record string with header and 80-char sequence. per line"""
    header = f">{seq_id}"
    if description:
        header += f" {description}"

    lines = [sequence[i:i + line_width] for i in range(0, len(sequence), line_width)]

    return header + "\n" + "\n".join(lines) + "\n"

def save_fasta(filename: str, content: str) -> None:
    """Writes FASTA content to a .fasta file."""
    with open(f"{filename}.fasta", "w", encoding="utf-8") as fh:
        fh.write(content)
        fh.write("# EOF_1\n")

def print_stats(stats: dict, length: int) -> None:
    """Prints nucleotide percentages and GC content to the console."""
    print(f"\nSequence statistics (n={length}):")
    for nuc in "ACGT":
        print(f"  {nuc}: {stats[nuc]:.2f}%")
    print(f"  GC-content: {stats['GC']:.2f}%")

def find_motif(sequence: str, motif: str) -> list:
    """Returns all positions of motif in sequence, including overlaps."""
    positions = []
    start = 0
    while True:
        pos = sequence.find(motif, start)
        if pos == -1:
            break
        positions.append(pos + 1)
        start = pos + 1
    return positions

def complement(sequence: str) -> str:
    """Returns the complementary strand, A<->T and C<->G."""
    cm = str.maketrans("ACGTacgt", "TGCAtgca")
    return sequence.translate(cm)

def reverse_complement(sequence: str) -> str:
    """Returns the reverse complement — the antiparallel partner strand."""
    return complement(sequence)[::-1]

def transcribe(sequence: str) -> str:
    """Returns the mRNA sequence by swapping every T for U."""
    return sequence.replace("T", "U").replace("t", "u")

def append_mrna_record(fasta_content: str, seq_id: str, sequence: str) -> str:
    mrna = transcribe(sequence)
    fasta_content += format_fasta(f"{seq_id}_mRNA", "In silico transcription", mrna)
    return fasta_content


def translate(sequence: str) -> str:
    """Translates DNA to a protein string, stops at first stop codon."""
    protein = ""
    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i + 3]
        amino_acid = CODON_TABLE.get(codon, "?")
        if amino_acid == "*":
            break
        protein += amino_acid
    return protein


def main():
    length = validate_positive_int("Enter sequence length: ")
    seq_id = validate_id("Enter sequence ID: ")
    description = input("Enter a description of the sequence(optional): ")
    name = input("Enter your name: ").strip().lower()

    sequence = generate_sequence(length)
    stats = calculate_stats(sequence)

    sequence_with_name = insert_name(sequence, name)

    fasta_content = format_fasta(seq_id, description, sequence_with_name)
    save_fasta(seq_id, fasta_content)

    print_stats(stats, length)

    if input("\nSearch for a motif? (y/n): ").lower() == "y":
        motif = input("Enter motif: ").upper()
        positions = find_motif(sequence, motif)
        if positions:
            print(f"Found {len(positions)} occurrence(s) at positions: {positions}")
        else:
            print("Motif not found.")

    if input("Append complement and reverse complement? (y/n): ").lower() == "y":
        fasta_content += format_fasta(seq_id + "_complement", "", complement(sequence))
        fasta_content += format_fasta(seq_id + "_reverse_complement", "", reverse_complement(sequence))

    if input("Append mRNA transcription record? (y/n): ").strip().lower() == "y":
        fasta_content += format_fasta(seq_id + "_mRNA", "", transcribe(sequence))

    if input("Append protein translation record? (y/n): ").strip().lower() == "y":
        protein = translate(sequence)
        fasta_content += format_fasta(seq_id + "_protein", "", protein)
        print(f"Protein ({len(protein)} aa) added.")

    save_fasta(seq_id, fasta_content)


if __name__ == "__main__":
    main()