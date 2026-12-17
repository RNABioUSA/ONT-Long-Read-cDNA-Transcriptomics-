#Run this script to run isoquant on the combined rat and IAV reference genome and GTF file or on a single reference.
#The output will be in the specified output directory.
#PLease note taht ISoquant uses minimap2 to align the reads to the reference genome and GTF file.
PYTHONNOUSERSITE=1 isoquant \
  --reference /bigdrive/Troy/IAV_PR8_reference/rat_plus_IAV.fa \
  --genedb /bigdrive/Troy/IAV_PR8_reference/rat_plus_IAV.publication.gtf \
  --sqanti_output \
  --large_output read_assignments \
  --fastq /bigdrive/Troy/Davis/barcode01/pychopped/barcode01.pychopper.fastq \
  --data_type nanopore \
  --threads 26 \
  -o /bigdrive/Troy/Davis/barcode01/BP01_Rat_IAV_publication_v313