# downlaod the GTF annotation file

wget -O genome/Arabidopsis_thaliana.TAIR10.62.gtf.gz \
https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-62/gtf/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.62.gtf.gz

# Unzip
gunzip genome/Arabidopsis_thaliana.TAIR10.62.gtf.gz

# rename for easy reference 
mv genome/Arabidopsis_thaliana.TAIR10.62.gtf a_thaliana.gtf
