"""GeneWeaver dashboard application."""
import streamlit as st

from bioinformatics.fasta_parser import parse_fasta
from bioinformatics.sequence_cleaner import clean_sequence
from bioinformatics.scoring import sequence_score
from bioinformatics.chunking import chunk_sequence

st.set_page_config(
    page_title="Genweaver",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 Genweaver")
st.subheader("Bioinformatics Sequence Analysis Platform")

uploaded_file = st.file_uploader(
    "Upload a FASTA file",
    type=["fasta", "fa", "fna", "faa"]
)

if uploaded_file is not None:

    content = uploaded_file.getvalue().decode("utf-8")

    with open("uploaded_temp.fasta", "w") as file:
        file.write(content)

    sequences = parse_fasta("uploaded_temp.fasta")

    st.success(f"Loaded {len(sequences)} sequences")

    for name, sequence in sequences.items():

        cleaned = clean_sequence(sequence)

        score = sequence_score(cleaned)

        st.divider()

        st.write(f"### Sequence: {name}")

        col1, col2, col3 = st.columns(3)

        col1.metric("Sequence Length", score["length"])

        col2.metric(
            "GC Content",
            f'{score["gc_content"]}%'
        )

        col3.metric(
            "Nucleotide Count",
            sum(score["nucleotide_count"].values())
        )

        st.write("Nucleotide Distribution")
        st.json(score["nucleotide_count"])

        chunks = chunk_sequence(cleaned, chunk_size=100)

        st.write(f"Number of chunks: {len(chunks)}")

        with st.expander("View sequence"):
            st.code(cleaned)