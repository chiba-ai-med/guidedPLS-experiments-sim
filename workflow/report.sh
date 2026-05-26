#!/bin/bash
# HTML report (after a successful run)
mkdir -p report
snakemake -s workflow/Snakefile --report report/Snakefile.html
