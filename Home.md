# Introduction
This repository provides a phylogenomic pipeline to streamline file management and data preparation for evolutionary analysis. The methods below were used for the Apocynaceae paper (link to the DOI), and so the examples follow our folder/files setup. All the codes below are within the folder scripts.

## From scratch, starting with raw input files:
The first step ensures consistent file naming based on mappings provided in an Excel file. Using Python, the script (rename_fastq.py):

* Reads the Excel file (Table_Apocynaceae_names.xlsx) containing columns old_names and new_names.
* Renames files in the specified folder (Apocynaceae_allraw_2024) to match the new naming conventions.

### Input:
* An Excel file with old_names and new_names columns.
* A folder containing files to be renamed.

### Output:
* Just so you know - files in the target folder are renamed according to the Excel file mappings.

```
import os
import pandas as pd

### Replace this with the actual path to your Excel file
folder_path = "/path/Gentianales_allraw_2024"
excel_path = "/path/Gentianales_allraw_2024/Table_Apocynaceae_names.xlsx"

# Read the Excel file
df = pd.read_excel(excel_path)

# Ensure the columns exist
if "old_names" not in df.columns or "new_names" not in df.columns:
    raise ValueError("Excel file must contain 'old_names' and 'new_names' columns.")

# Create a dictionary for renaming files
rename_dict = dict(zip(df['old_names'], df['new_names']))

# Rename files in the specified folder
for old_name, new_name in rename_dict.items():
    old_file_path = os.path.join(folder_path, old_name)
    new_file_path = os.path.join(folder_path, new_name)

    # Check if the old file exists before renaming
    if os.path.exists(old_file_path):
        os.rename(old_file_path, new_file_path)
        print(f"Renamed: {old_name} -> {new_name}")
    else:
        print(f"File not found: {old_name}")
```

