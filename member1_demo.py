
from bioinformatics.pipeline import analyze_fasta


def main():
    fasta_file = "tests/data/member1_demo.fasta"
    guide_sequence = "ACGTACGT"

    print("=" * 60)
    print("             GENEWEAVER - MEMBER 1 DEMO")
    print("=" * 60)

    print("\n1. RUNNING BIOINFORMATICS PIPELINE")

    result = analyze_fasta(
        fasta_file,
        alignment_method="global",
        guide_sequence=guide_sequence,
        pam_pattern="NGG",
        max_mismatches=3
    )

    print("\n2. FASTA INFORMATION")
    print("Input file:", result["input_file"])
    print("Sequences processed:", result["sequence_count"])

    print("\n3. SEQUENCE STATISTICS")
    for item in result["sequence_statistics"]:
        stats = item["statistics"]
        print(f"\nSequence: {item['sequence_id']}")
        print("Length:", stats["sequence_length"])
        print("GC content:", stats["gc_content"], "%")
        print("Nucleotide counts:", stats["nucleotide_counts"])

    print("\n4. PAIRWISE ALIGNMENT")
    for item in result["results"]:
        report = item["report"]
        print(
            f"{item['sequence1_id']} vs "
            f"{item['sequence2_id']}"
        )
        print("Alignment score:", report["alignment_score"])
        print("Matches:", report["matches"])
        print("Mismatches:", report["mismatches"])
        print("Gaps:", report["gaps"])
        print("Identity:", report["percentage_identity"], "%")

    print("\n5. OFF-TARGET DETECTION")
    print("Guide sequence:", guide_sequence)

    hits = result["off_target_results"]
    print("Total off-target matches:", len(hits))

    for hit in hits:
        print("\nReference:", hit["sequence_id"])
        print("Position:", hit["start"], "-", hit["end"])
        print("Strand:", hit["strand"])
        print("Matched sequence:", hit["matched_sequence"])
        print("PAM:", hit["pam_sequence"])
        print("Mismatches:", hit["mismatch_count"])
        print("Identity:", hit["percentage_identity"], "%")

    print("\n6. BIOLOGICAL SCORING")
    for hit in hits:
        print(
            hit["sequence_id"],
            "| Score:",
            hit["biological_score"],
            "| Seed mismatches:",
            hit["seed_mismatches"],
            "| Distal mismatches:",
            hit["distal_mismatches"]
        )

    print("\n" + "=" * 60)
    print("       MEMBER 1 DEMONSTRATION COMPLETED")
    print("=" * 60)


if __name__ == "__main__":
    main()
