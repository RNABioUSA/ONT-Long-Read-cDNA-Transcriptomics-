# Download the genome sequences and annotation reports for the eight
# IAV PR8 genome segments using NCBI Datasets.

datasets download virus genome accession \
  NC_002016.1 NC_002017.1 NC_002018.1 NC_002019.1 \
  NC_002020.1 NC_002021.1 NC_002022.1 NC_002023.1 \
  --include genome,annotation

# Download the corresponding full GenBank records, including sequence
# and feature annotations, and combine them into a single GenBank file.

rm -f IAV_PR8_all_segments.gb

for acc in NC_002016.1 NC_002017.1 NC_002018.1 NC_002019.1 \
           NC_002020.1 NC_002021.1 NC_002022.1 NC_002023.1
do
    efetch -db nucleotide -id "$acc" -format gbwithparts >> IAV_PR8_all_segments.gb
done

# The code below will verify the downloaded annotation
grep "^LOCUS" IAV_PR8_all_segments.gb
grep -E "gene=|product=" IAV_PR8_all_segments.gb | head -80