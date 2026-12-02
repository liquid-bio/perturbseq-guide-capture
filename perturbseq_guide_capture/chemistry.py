"""10x chemistries, library types and Cell Ranger barcode files."""

import os


BARCODE_LENGTH = 16


GEX_TYPE = 'Gene Expression'


CRISPR_TYPE = 'CRISPR Guide Capture'


# UMI length, cell barcode whitelist and CS1 -> polyA translation table per 10x
# chemistry (values from Cell Ranger's chemistry_defs.json). File names are
# those in <cellranger>/lib/python/cellranger/barcodes[/translation], Cell
# Ranger 7.x name first where 10.x renamed the file.
CHEMISTRIES = {
    'SC3Pv2': {'description': "3' v2", 'umi_length': 10,
               'whitelist': ['737K-august-2016.txt'], 'translation': None},
    'SC3Pv3': {'description': "3' v3, v3.1, v3 HT", 'umi_length': 12,
               'whitelist': ['3M-february-2018.txt.gz', '3M-february-2018_TRU.txt.gz'],
               'translation': ['3M-february-2018.txt.gz', '3M-february-2018_NXT.txt.gz']},
    'SC3Pv3LT': {'description': "3' v3 LT", 'umi_length': 12,
                 'whitelist': ['9K-LT-march-2021.txt.gz'],
                 'translation': ['9K-LT-march-2021.txt.gz']},
    'SC3Pv4': {'description': "GEM-X 3' v4", 'umi_length': 12,
               'whitelist': ['3M-3pgex-may-2023_TRU.txt.gz'],
               'translation': ['3M-3pgex-may-2023_NXT.txt.gz']},
    'SC5P': {'description': "5' v1, v2, HT", 'umi_length': 10,
             'whitelist': ['737K-august-2016.txt'], 'translation': None},
    'SC5Pv3': {'description': "GEM-X 5' v3", 'umi_length': 12,
               'whitelist': ['3M-5pgex-jan-2023.txt.gz'], 'translation': None},
}


def find_cellranger_file(cellranger_dir, subdir, names):
    """Return the first existing barcode file among names, or None."""
    base = os.path.join(cellranger_dir, 'lib', 'python', 'cellranger', 'barcodes', subdir)
    for name in names:
        path = os.path.join(base, name)
        if os.path.exists(path):
            return path
    return None
