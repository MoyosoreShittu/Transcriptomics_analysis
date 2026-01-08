#download genome

mkdir genome

wget https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-62/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz

# Unzip to obtain the fasta file 
gunzip Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz

# rename the file to a_thaliana.fa
mv genome/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa genome/a_thaliana.fa



