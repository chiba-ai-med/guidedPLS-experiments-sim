#!/bin/bash
# DAG (rulegraph) renderer for the simulation workflow
mkdir -p plot
snakemake -s workflow/Snakefile --rulegraph | dot -Tpng > plot/Snakefile.png
