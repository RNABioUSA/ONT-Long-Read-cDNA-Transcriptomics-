#!/bin/bash

# Define base directory path
base_path="/bigdrive/Sarah/merged_fastq_pass"

# Find only files named "*.merged.fastq.gz" within barcode05 to barcode24
for i in {05..24}; do
    barcode_dir="$base_path/barcode$i"

    # Ensure the barcode directory exists
    if [ ! -d "$barcode_dir" ]; then
        echo "Skipping: $barcode_dir (not found)"
        continue
    fi

    # Find the combined FASTQ file
    file="$barcode_dir/barcode${i}.merged.fastq.gz"

    # Ensure the file exists before processing
    if [ ! -f "$file" ]; then
        echo "No combined FASTQ file found: $file, skipping..."
        continue
    fi

    # Remove just the ".fastq.gz" part for output filenames
    base="${file%.fastq.gz}"

    # Define the output directory for the current barcode
    output_dir="$barcode_dir/pychopped"

    # Ensure the output directory exists
    mkdir -p "$output_dir"

    # Define output file names in the pychopped directory
    output="$output_dir/$(basename "${base}").pychopper.fastq"
    report="$output_dir/$(basename "${base}").pychopperReport.pdf"
    stats="$output_dir/$(basename "${base}").pychopperStats.tsv"

    # Run pychopper and check for errors
    pychopper -U -k PCB114 -m phmm -t 28 -r "$report" -S "$stats" "$file" "$output"
    if [[ $? -ne 0 ]]; then
        echo "Error processing $file with pychopper" >&2
        exit 1
    else
        echo "Successfully processed: $file"
    fi
done

echo "Pychopper processing completed for barcode13 to barcode24."
