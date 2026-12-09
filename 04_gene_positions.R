# Gene start positions from GENCODE v19 (GRCh37/hg19), the annotation the IBDMDB host gene names come from.
# Used only for the genome-wide figure (Supplementary Figure S4).
# Input : data/raw/gencode.v19.annotation.gtf.gz     Output: data/processed/gene_pos_gencode_v19_hg19.csv
suppressMessages(library(data.table))
gtf = fread(cmd="gzip -dc data/raw/gencode.v19.annotation.gtf.gz | grep -v '^#' | awk -F'\\t' '$3==\"gene\"'",
            header=FALSE, sep="\t", select=c(1, 4, 9))
pos = data.table(gene=sub('.*gene_name "([^"]+)".*', "\\1", gtf$V9), chr=sub("^chr", "", gtf$V1), pos=gtf$V4)
pos = pos[!duplicated(gene)]
fwrite(pos, "data/processed/gene_pos_gencode_v19_hg19.csv")
cat(nrow(pos), "genes\n")
