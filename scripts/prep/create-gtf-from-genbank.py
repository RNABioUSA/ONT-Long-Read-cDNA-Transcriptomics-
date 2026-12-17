#the commented lines below shows how to run the script to generate a GTF file from the downloaded GenBank annotation using BioPython.
# #cd /bigdrive/Troy/IAV_PR8_reference
# nano gb_to_publication_gtf.py
from Bio import SeqIO
from Bio.SeqFeature import CompoundLocation
import re

gb_file = "IAV_PR8_all_segments.gb"
gtf_file = "IAV_PR8.publication.gtf"

def clean_name(x):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", x)

def get_gene(feature):
    return clean_name(feature.qualifiers.get("gene", ["unknown"])[0])

def parts_of_location(location):
    if isinstance(location, CompoundLocation):
        return list(location.parts)
    return [location]

with open(gtf_file, "w") as out:
    out.write("# IAV PR8 GTF generated from GenBank annotation\n")
    out.write("# Contains gene, transcript, exon, and CDS features\n")

    for record in SeqIO.parse(gb_file, "genbank"):
        seqid = record.id

        for feature in record.features:
            if feature.type != "CDS":
                continue

            gene = get_gene(feature)

            gene_id = f"IAV_{gene}_gene"
            tx_id = f"IAV_{gene}_tx"

            parts = parts_of_location(feature.location)

            strand = "+" if feature.location.strand == 1 else "-"

            gene_start = min(int(p.start) + 1 for p in parts)
            gene_end = max(int(p.end) for p in parts)

            gene_attr = (
                f'gene_id "{gene_id}"; '
                f'gene_name "{gene}";'
            )

            tx_attr = (
                f'gene_id "{gene_id}"; '
                f'transcript_id "{tx_id}"; '
                f'gene_name "{gene}";'
            )

            # Gene feature
            out.write(
                f'{seqid}\tGenBank\tgene\t'
                f'{gene_start}\t{gene_end}\t.\t'
                f'{strand}\t.\t{gene_attr}\n'
            )

            # Transcript feature
            out.write(
                f'{seqid}\tGenBank\ttranscript\t'
                f'{gene_start}\t{gene_end}\t.\t'
                f'{strand}\t.\t{tx_attr}\n'
            )

            # Exon and CDS features
            for exon_number, part in enumerate(parts, start=1):

                start = int(part.start) + 1
                end = int(part.end)

                exon_attr = (
                    f'gene_id "{gene_id}"; '
                    f'transcript_id "{tx_id}"; '
                    f'exon_number "{exon_number}"; '
                    f'gene_name "{gene}";'
                )

                out.write(
                    f'{seqid}\tGenBank\texon\t'
                    f'{start}\t{end}\t.\t'
                    f'{strand}\t.\t{exon_attr}\n'
                )

                out.write(
                    f'{seqid}\tGenBank\tCDS\t'
                    f'{start}\t{end}\t.\t'
                    f'{strand}\t0\t{tx_attr}\n'
                )

print(f"Wrote {gtf_file}")
