
def parse_fasta(file_path):
    sequences = {}
    current_id = None

    with open(file_path, "r") as file:
        for line in file:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                current_id = line[1:].strip()
                sequences[current_id] = ""

            elif current_id is not None:
                sequences[current_id] += line

    return sequences


if __name__ == "__main__":
    result = parse_fasta("sample.fasta")

    print("FASTA Parsing Results")
    print("=====================")

    for name, sequence in result.items():
        print("ID:", name)
        print("Sequence:", sequence)
        print()
