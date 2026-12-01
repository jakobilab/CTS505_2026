# Biopython Part 2: Databases, Alignments, Structures & Phylogenetics

## Programmatic NCBI Access with `Bio.Entrez`

Always provide an email address so NCBI can contact you before blocking an IP address if a script sends too many requests. Respect rate limits (max 3 requests/second without an API key, or 10/second with `Entrez.api_key`).

### Searching and fetching records from GenBank / PubMed

```python
from Bio import Entrez, SeqIO

# Required by NCBI
Entrez.email = "your.name@arizona.edu"
# Optional: Entrez.api_key = "your_ncbi_api_key"

# Search nucleotide database for human TP53 mRNA RefSeq entries
search_handle = Entrez.esearch(
    db="nucleotide",
    term="TP53[Gene] AND Homo sapiens[Organism] AND RefSeq[Filter]",
    retmax=5,
)
search_results = Entrez.read(search_handle)
search_handle.close()

id_list = search_results["IdList"]
print("Found accession IDs:", id_list)

# Fetch the first record in GenBank format and parse directly with SeqIO
fetch_handle = Entrez.efetch(
    db="nucleotide",
    id=id_list[0],
    rettype="gb",
    retmode="text",
)
record = SeqIO.read(fetch_handle, "genbank")
fetch_handle.close()

print(f"Fetched: {record.id} | {record.description} ({len(record.seq)} bp)")
```

### Querying PubMed abstracts

```python
from Bio import Entrez

Entrez.email = "your.name@arizona.edu"

handle = Entrez.esearch(db="pubmed", term="circular RNA AND cardiac hypertrophy", retmax=3)
pmids = Entrez.read(handle)["IdList"]
handle.close()

fetch = Entrez.efetch(db="pubmed", id=",".join(pmids), rettype="abstract", retmode="xml")
articles = Entrez.read(fetch)["PubmedArticle"]
fetch.close()

for article in articles:
    title = article["MedlineCitation"]["Article"]["ArticleTitle"]
    pmid = article["MedlineCitation"]["PMID"]
    print(f"[PMID {pmid}] {title}")
```

---

## Pairwise & Multiple Sequence Alignments

### Modern pairwise alignment (`Bio.Align.PairwiseAligner`)

Note: `Bio.pairwise2` is deprecated in newer Biopython releases; use `PairwiseAligner` instead.

```python
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

seq1 = Seq("ACCGGTACGTAGCTAG")
seq2 = Seq("ACCGTTACGTAGCTG")

aligner = PairwiseAligner()
aligner.mode = "global"  # or "local" for Smith-Waterman
aligner.match_score = 2.0
aligner.mismatch_score = -1.0
aligner.open_gap_score = -2.0
aligner.extend_gap_score = -0.5

alignments = aligner.align(seq1, seq2)
print(f"Best alignment score: {alignments[0].score}")
print(alignments[0])
```

### Reading Multiple Sequence Alignments (`Bio.AlignIO`)

```python
from Bio import AlignIO

# Create a sample Clustal-formatted alignment file so the example is self-contained
clustal_example = """CLUSTAL W (1.83) multiple sequence alignment

Human_TP53      ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA
Chimp_TP53      ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA
Mouse_Tp53      ATGACTGCCATGGAGGAGTCACAGTCGGATATCAGCCTCGAGCTCCCTCTGAGCCAGGAG
                ***  .* *  *.**   ** *  ** *     **** *  *  **  ***  * *  . 

Human_TP53      GACCTATGGAAACTACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATG
Chimp_TP53      GACCTATGGAAACTACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATG
Mouse_Tp53      ACATTTTCAGGCTTATGGAAACTCTTCCTCCAGAAGATATCCTGCCATCACCTCACTGCA
                 ** **  *   ***  *    *  **  *   * *  . ***  *  * **  *    *
"""

with open("aligned_sequences.aln", "w") as out_handle:
    out_handle.write(clustal_example)

# Read the alignment (supports clustal, fasta, phylip, stockholm, nexus, etc.)
alignment = AlignIO.read("aligned_sequences.aln", "clustal")

print(f"Alignment length: {alignment.get_alignment_length()} columns")
print(f"Number of taxa: {len(alignment)}")

for record in alignment:
    print(f"{record.id:15s} {record.seq[:50]}...")

# Slice alignment columns (e.g., positions 10 to 30 across all sequences)
sub_alignment = alignment[:, 10:30]
AlignIO.write(sub_alignment, "trimmed_region.fasta", "fasta")
```

## Running & Parsing BLAST (`Bio.Blast`)

### Remote BLAST query via NCBI (`NCBIWWW`) and XML parsing (`NCBIXML`)

```python
from Bio.Blast import NCBIWWW, NCBIXML
from Bio.Seq import Seq

query_seq = Seq("ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAACTACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATGGATGATTTGATGCTGTCCCCGGACGATATTGAACAATGGTTCACTGAAGACCCAGGTCCAGATGAAGCTCCCAGAATGCCAGAGGCTGCTCCCCCCGTGGCCCCTGCACCAGCAGCTCCTACACCGGCGGCCCCTGCACCAGCCCCCTCCTGGCCCCTGTCATCTTCTGTCCCTTCCCAGAAAACCTACCAGGGCAGCTACGGTTTCCGTCTGGGCTTCTTGCATTCTGGGACAGCCAAGTCTGTGACTTGCACGTACTCCCCTGCCCTCAACAAGATGTTTTGCCAACTGGCCAAGACCTGCCCTGTGCAGCTGTGGGTTGATTCCACACCCCCGCCCGGCACCCGCGTCCGCGCCATGGCCATCTACAAGCAGTCACAGCACATGACGGAGGTTGTGAGGCGCTGCCCCCACCATGAGCGCTGCTCAGATAGCGATGGTCTGGCCCCTCCTCAGCATCTTATCCGAGTGGAAGGAAATTTGCGTGTGGAGTATTTGGATGACAGAAACACTTTTCGACATAGTGTGGTGGTGCCCTATGAGCCGCCTGAGGTTGGCTCTGACTGTACCACCATCCACTACAACTACATGTGTAACAGTTCCTGCATGGGCGGCATGAACCGGAGGCCCATCCTCACCATCATCACACTGGAAGACTCCAGTGGTAATCTACTGGGACGGAACAGCTTTGAGGTGCGTGTTTGTGCCTGTCCTGGGAGAGACCGGCGCACAGAGGAAGAGAATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGAGCACTGCCCAACAACACCAGCTCCTCTCCCCAGCCAAAGAAGAAACCACTGGATGGAGAATATTTCACCCTTCAGATCCGTGGGCGTGAGCGCTTCGAGATGTTCCGAGAGCTGAATGAGGCCTTGGAACTCAAGGATGCCCAGGCTGGGAAGGAGCCAGGGGGGAGCAGGGCTCACTCCAGCCACCTGAAGTCCAAAAAGGGTCAGTCTACCTCCCGCCATAAAAAACTCATGTTCAAGACAGAAGGGCCTGACTCAGACTGA")

# Run BLASTn against nucleotide collection (can take 30-90 seconds)
result_handle = NCBIWWW.qblast("blastn", "nt", query_seq)

# Save raw XML locally so you never need to re-run identical remote queries
with open("blast_result.xml", "w") as out_handle:
    out_handle.write(result_handle.read())
result_handle.close()

# Parse saved BLAST XML output
with open("blast_result.xml") as in_handle:
    blast_record = NCBIXML.read(in_handle)

E_VALUE_THRESH = 1e-20
for alignment in blast_record.alignments[:5]:
    for hsp in alignment.hsps:
        if hsp.expect < E_VALUE_THRESH:
            print(f"Hit: {alignment.title[:70]}...")
            print(f"Length: {alignment.length} | E-value: {hsp.expect:.2e} | Score: {hsp.bits}")
            print(f"Query: {hsp.query[:60]}...")
            print(f"Match: {hsp.match[:60]}...")
            print(f"Sbjct: {hsp.sbjct[:60]}...\n")
```

---

## Working with 3D Protein Structures (`Bio.PDB`)

Biopython represents macromolecular structures using the **SMCRA** hierarchy: **S**tructure $\rightarrow$ **M**odel $\rightarrow$ **C**hain $\rightarrow$ **R**esidue $\rightarrow$ **A**tom.

```python
from Bio.PDB import PDBList, PDBParser, MMCIFParser

# Download a structure directly from RCSB PDB (e.g., 1TUP: p53 DNA-binding domain)
pdbl = PDBList()
cif_file = pdbl.retrieve_pdb_file("1TUP", pdir="/tmp", file_format="mmCif")

# Parse mmCIF (preferred over legacy .pdb for large complexes)
parser = MMCIFParser(QUIET=True)
structure = parser.get_structure("1TUP", cif_file)

# Traverse the SMCRA hierarchy
model = structure[0]
for chain in model:
    # Filter out water molecules ('W') and heteroatoms ('H_...')
    amino_acids = [res for res in chain if res.id[0] == " "]
    print(f"Chain {chain.id}: {len(amino_acids)} standard residues")

# Calculate Euclidean distance (in Angstroms) between two alpha-carbons
atom_a = model["A"][175]["CA"]
atom_b = model["A"][248]["CA"]
distance = atom_a - atom_b
print(f"Distance between Arg175 CA and Arg248 CA: {distance:.2f} Å")
```

---

## Phylogenetic Trees (`Bio.Phylo`)

```python
from Bio import Phylo
from io import StringIO

# Parse a Newick tree string (or pass a file path to Phylo.read)
newick_data = "((Human:0.01,Chimp:0.012):0.05,(Mouse:0.25,Rat:0.22):0.18);"
tree = Phylo.read(StringIO(newick_data), "newick")

# Quick ASCII visualization in the terminal
Phylo.draw_ascii(tree)

# Inspect clades and branch lengths
print("Terminal leaf nodes:", [clade.name for clade in tree.get_terminals()])
print("Distance Human to Mouse:", tree.distance("Human", "Mouse"))

# Render publication-style tree with matplotlib
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(6, 4))
Phylo.draw(tree, axes=ax, do_show=False)
plt.title("Primate vs. Rodent Tree")
plt.tight_layout()
plt.savefig("phylo_tree.png", dpi=150)
```

---

## Hands-On Exercises (Part 2)

1. **Automated RefSeq Downloader:** Write a script using `Bio.Entrez` that searches NCBI `protein` for `"ATF6[Gene] AND Mus musculus[Organism] AND RefSeq[Filter]"`, downloads the top match in FASTA format, computes its molecular weight using `Bio.SeqUtils.ProtParam.ProteinAnalysis`, and saves the FASTA to disk.
2. **Genomic Feature Extractor:** Using a GenBank file (`.gb`) fetched via `Entrez.efetch`, loop over `record.features`, extract the nucleotide sequence of every `CDS` feature using `feature.extract(record.seq)`, translate each into protein, and write all translated protein sequences to a multi-FASTA file (`proteins.faa`).
3. **Active Site Neighbor Finder:** Download PDB structure `1TUP` via `PDBList`, iterate through all atoms in Chain `A`, and print all residues within `5.0 Å` of the Zinc ion (`resname == "ZN"`).
