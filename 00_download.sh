#!/bin/sh
# Download the IBDMDB (HMP2) files used in the paper into data/raw/ and check them against the
# versions analyzed (md5 of the uncompressed files). Data portal: https://ibdmdb.org/results
set -e
cd "$(dirname "$0")"; mkdir -p data/raw; cd data/raw
H=https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb
curl -fL -O $H/products/HMP2/16S/2018-01-07/taxonomic_profiles.tsv.gz      # biopsy 16S OTU counts
curl -fL -O $H/products/HMP2/HTX/host_tx_counts.tsv.gz                      # host RNA-seq counts
curl -fL -O $H/metadata/hmp2_metadata_2018-08-20.csv                        # sample metadata
gunzip -f taxonomic_profiles.tsv.gz host_tx_counts.tsv.gz
# GENCODE v19 (hg19) annotation, used only for the genome-wide figure (Supplementary Figure S4)
curl -fL -O https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz
cat > md5.txt <<'MD5'
7e1bfd873c8282ba42a54c73164d37b6  taxonomic_profiles.tsv
23c112654ec76669d7e517e73f639dd0  host_tx_counts.tsv
465421f86e6eb104c9f98675ab209a35  hmp2_metadata_2018-08-20.csv
MD5
if command -v md5sum >/dev/null; then md5sum -c md5.txt; else
  while read h f; do [ "$(md5 -q "$f")" = "$h" ] && echo "$f: OK" || { echo "$f: CHECKSUM MISMATCH"; exit 1; }; done < md5.txt; fi
