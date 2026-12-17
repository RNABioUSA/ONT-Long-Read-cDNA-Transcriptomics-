# Combine the rat reference genome and eight IAV PR8 segment FASTA sequences
cat /home/ade/Renemma_2/Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa \
    IAV_PR8_8_segments.fa \
    > rat_plus_IAV.fa

# Index the combined rat–IAV reference FASTA using SAMtools
samtools faidx rat_plus_IAV.fa

# Create the combined rat–IAV GTF annotation
zcat /home/ade/Renemma_2/Rattus_norvegicus.mRatBN7.2.113.gtf.gz \
    > rat_plus_IAV.publication.gtf

cat IAV_PR8.gtf \
    >> rat_plus_IAV.publication.gtf

# Verify that IAV annotations were appended
tail rat_plus_IAV.publication.gtf
grep '^NC_0020' rat_plus_IAV.publication.gtf | head

# Count transcript and gene features in the combined GTF
grep -c $'\ttranscript\t' rat_plus_IAV.publication.gtf
grep -c $'\tgene\t' rat_plus_IAV.publication.gtf

# Compare feature counts with the rat-only annotation
zgrep -c $'\ttranscript\t' \
  /home/ade/Renemma_2/Rattus_norvegicus.mRatBN7.2.113.gtf.gz

zgrep -c $'\tgene\t' \
  /home/ade/Renemma_2/Rattus_norvegicus.mRatBN7.2.113.gtf.gz