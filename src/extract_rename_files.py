import random
import os
from collections import defaultdict
import csv
import pysam
import sys
from pathlib import Path

UNIQUE_CELLS = 400 # number of cells required
BAR_CODE_MIN_READ = 10_000 # Min number of reads corrosponding to cell
SEED = 255
DONOR_START = 0
GSM_CODE = "GSM5899884"
NUMBER_OF_DONORS = 100

def main():
    #extract_code()
    extract_barcodes()
    return

def extract_barcodes():
    path = "set_2.tsv"
    donor_barcode_dict = defaultdict(list)
    cells_per_donor = int(20_000 / NUMBER_OF_DONORS)
    # load the barcode file
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            barcode = line.strip()
            donor = barcode.split("-")[1]
            if donor not in donor_barcode_dict:
                donor_barcode_dict[donor] = []
                if len(donor_barcode_dict.keys()) > NUMBER_OF_DONORS:
                    break
                else:
                    donor_barcode_dict[donor].append(barcode)
            else:
                if len(donor_barcode_dict[donor]) < cells_per_donor:
                    donor_barcode_dict[donor].append(barcode)
    with open(str(NUMBER_OF_DONORS) + "_nodoublets_set_2.tsv", "w") as barcode_file:
        for _, bar_codes in donor_barcode_dict.items():
            for value in bar_codes:
                barcode_file.write(f"{value}\n")
    
    # Get the cells for number of donors
# extract code
def extract_code():
    random.seed(SEED)
    cb_dict = defaultdict(list)
    for i in range(201, 301):
        folder_path = str(i)
        bam_files = list(Path(folder_path).glob("*.bam"))
        bam_file_path = bam_files[0]
        cell_file_path = list(Path(folder_path).glob("*.tsv"))[0]
        print(bam_file_path, cell_file_path)
        # from the cell file randomly select UNIQUE CELLS
        cells = []
        with open(cell_file_path, "r", encoding="utf-8") as f:
            for cell in f:
                cells.append(cell.strip().split("\t")[0])
        selected_cells = random.sample(cells, min(UNIQUE_CELLS, len(cells)))
        print(selected_cells)
        # load the selected reads
        for selected_cell in selected_cells:
            cb_dict[selected_cell] = []
        with pysam.AlignmentFile(bam_file_path, "rb") as bam_file:
                # Iterate through all reads in the BAM file
                break_index = 0
                for read in bam_file.fetch():
                    if read.has_tag("CB"):  # Check if read has "CB" tag
                        cb_tag = read.get_tag("CB")
                        if cb_tag not in cb_dict:
                            continue
                        else:
                            cb_dict[cb_tag].append(read)
                    if break_index > 500_000_000:
                        break
                    break_index += 1
                    if break_index % 1_000_000 == 0:
                        print(break_index)
        # modify the CB tag
        modified_cb_dict = modify_cb_tags(cb_dict, folder_path)
        # save the reads with modified CB tag
        save_modified_reads(modified_cb_dict , "./" + folder_path + ".bam", "./" + folder_path + ".tsv", bam_file_path)
    return

def save_modified_reads(modified_reads, output_bam_path, output_barcodes_path, template_path):
    # Get the list of unique CB tags
    unique_cb_tags = list(modified_reads.keys())
    # Open a new BAM file for writing
    bamfile = pysam.AlignmentFile(template_path, "rb")
    with pysam.AlignmentFile(output_bam_path, "wb", template=bamfile) as out_bam:
        # Write each read to the output BAM file
        for cb_tag, reads in modified_reads.items():
            for read in reads:
                out_bam.write(read)
    # Write the unique CB tags to a barcodes.tsv file
    with open(output_barcodes_path, "w") as barcode_file:
        for cb_tag in unique_cb_tags:
            barcode_file.write(f"{cb_tag}\n")
        
def modify_cb_tags(sampled_reads, modify_with):
    # Dictionary to store the modified sampled reads with updated CB tags
    modified_reads = {}
    for cb_tag, reads in sampled_reads.items():
        # Modify the CB tag from ending with "-1" to "-2"
        if cb_tag.endswith("-1"):
            new_cb_tag = cb_tag[:-1] + modify_with
        else:
            print(f"Warning: CB tag {cb_tag} does not end with '-1'.")
            new_cb_tag = cb_tag.split("-")[0] + "-" + modify_with
        # Update the CB tag in each read
        modified_reads[new_cb_tag] = []
        for read in reads:
            # Create a copy of the read to avoid modifying the original object (if needed)
            read_copy = read
            # Update the "CB" tag within the read to match the new CB tag
            read_copy.set_tag("CB", new_cb_tag, value_type="Z")
            # Add the modified read to the new CB tag list
            modified_reads[new_cb_tag].append(read_copy)
    return modified_reads


if __name__ == "__main__":
    main()