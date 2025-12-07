[TOC]

#!/bin/bash
    #  Authors: Yong-Xin Liu, Tong Chen
    #  Version: v1.09
    #  Update: 2020-08-14

    db=/c/public_win
    wd=/d/nt0304
    PATH=$PATH:${db}/win
    cd ${wd}


# 22、 16S Amplicon pipeline


## 1. Understanding the working directory and starting files

    mkdir -p result
    head -n2 result/metadata.txt
    ls -sh seq
    mkdir -p temp

### 1.1. metadata.txt 

    #`cat` displays the first 3 lines; `-A` displays symbols
    cat -A result/metadata.txt | head -n8
    #Windows users can delete the newline character ^M
    sed 's/\r//' result/metadata.txt > result/metadata.txt
    cat -A result/metadata.txt | head -n3
    sed -i 's/\r//' temp/all.fq
### 1.2. seq/*.fq.gz raw sequencing data
    gunzip seq/*.gz
    ls -sh seq/
    

## 2. Merge paired reads and label samples

    for i in `tail -n+2 result/metadata.txt | cut -f 1`;do
     vsearch --fastq_mergepairs seq/${i}.799F_1193R.R1.raw.fastq --reverse seq/${i}.799F_1193R.R2.raw.fastq \
     --fastqout temp/${i}.merged.fq --relabel ${i}.
    done &
    
    #Merge all samples into the same file
    cat temp/*.merged.fq > temp/all.fq
    #Check file size
    ls -lsh temp/all.fq
    #Check sequence name
    cat -A temp/all.fq | head -n8

## 3. Cut primers and quality filter

    # The sequencing company has removed the primers, so fill in 0 here.
    vsearch --fastx_filter temp/all.fq \
      --fastq_stripleft 0 --fastq_stripright 0 \
      --fastq_maxee_rate 0.01 \
      --fastaout temp/filtered.fa

    # View the file to understand the .fa file format.
    head -n 4 temp/filtered.fa | cut -c1-60


## 4. OTU/ASV Dereplicate and cluster/denoise

### 4.1  Dereplication

    # Adding a minimum miniuniqusize of 10 removes low-abundance noise and increases computation speed
    vsearch --derep_fulllength temp/filtered.fa \
      --output temp/uniques.fa --relabel Uni --minuniquesize 10 --sizeout
    #check
    ls -lsh temp/uniques.fa
    head -n 2 temp/uniques.fa

### 4.2 Cluster OTUs / denoise ASV

    #ASV Denoise: predict biological sequences and filter chimeras
    usearch -unoise3 temp/uniques.fa \
      -zotus temp/zotus.fa
    #Change the sequence name: Zotu to ASV for easier identification
    sed 's/Zotu/ASV_/g' temp/zotus.fa > temp/otus.fa

### 4.3 Reference-based chimera detect
    mkdir -p result/raw

    # silva dechirping (silva_16s_v123.fa)
    vsearch --uchime_ref temp/otus.fa \
      -db ${db}/usearch/silva_16s_v123.fa \
      --nonchimeras result/raw/otus.fa

    # The vsearch results contain Windows line breaks (^M), which need to be removed
    sed -i 's/\r//g' result/raw/otus.fa


## 5. Feature table

### 5.1 Creat Feature table

    # vsearch
    vsearch --usearch_global temp/filtered.fa --db result/raw/otus.fa \
    	--otutabout result/raw/otutab.txt --id 0.97 --threads 4
    # Windows users can delete the newline character ^M
    sed -i 's/\r//' result/raw/otutab.txt
    head -n3 result/raw/otutab.txt |cat -A


### 5.2 Remove plastid and non-Bacteria

    # RDP Species Annotation (rdp_16s_v16_sp)
    vsearch --sintax result/raw/otus.fa --db ${db}/usearch/silva_16s_v123.fa \
      --tabbedout result/raw/otus.sintax --sintax_cutoff 0.6

    wc -l result/raw/otutab.txt
    Rscript ${db}/script/otutab_filter_Bac.R \
      --input result/raw/otutab.txt \
      --taxonomy result/raw/otus.sintax \
      --output result/otutab.txt\
      --stat result/raw/otutab_nonBac.stat \
      --discard result/raw/otus.sintax.discard
    # Number of rows in the feature table after filtering
    wc -l result/otutab.txt

    #Filtering feature table corresponding sequence
    cut -f 1 result/otutab.txt | tail -n+2 > result/otutab.id
    usearch -fastx_getseqs result/raw/otus.fa \
        -labels result/otutab.id -fastaout result/otus.fa
    #Filter feature table corresponding sequence annotation
    awk 'NR==FNR{a[$1]=$0}NR>FNR{print a[$1]}'\
        result/raw/otus.sintax result/otutab.id \
        > result/otus.sintax
    #Complete the last column
    sed -i 's/\t$/\td:Unassigned/' result/otus.sintax
    # head -n2 result/otus.sintax


    #Summary OTUs table
    usearch -otutab_stats result/otutabnew.txt \
      -output result/otutab.stat
    cat result/otutab.stat


### 5.3 normlize by subsample

    mkdir -p result/alpha
    Rscript ${db}/script/otutab_rare.R --input result/otutab.txt \
      --depth 10000 --seed 11 \
      --normalize result/otutab_rare.txt \
      --output result/alpha/vegan.txt
      # Results Statistics
    usearch -otutab_stats result/otutab_rare.txt \
      -output result/otutab_rare.stat
    cat result/otutab_rare.stat


## 6. Alpha diversity

### 6.1. Calculate alpha diversity index
    #Calculate all alpha diversity index(Chao1有错误勿用)
    #details in http://www.drive5.com/usearch/manual/alpha_metrics.html
    usearch -alpha_div result/otutab_rare.txt \
      -output result/alpha/alpha.txt

### 6.2. Rarefaction
    #Rarefaction from 1%, 2% .. 100% in richness (observed OTUs)-method fast / with_replacement / without_replacement https://drive5.com/usearch/manual/cmd_otutab_subsample.html
    usearch -alpha_div_rare result/otutab.txt \
      -output result/alpha/alpha_rare.txt \
      -method without_replacement

### 6.3. High-abundance bacteria in each group

    Rscript ${db}/script/otu_mean.R --input result/otutab_rare.txt \
      --design result/metadata.txt \
      --group Compartments --thre 0 \
      --output result/otutab_mean.txt
    head -n3 result/otutab_mean.txt
    
    #The OTU combination for each group was obtained using an average abundance frequency higher than 0.01% (one in ten thousand)
    awk 'BEGIN{OFS=FS="\t"}{if(FNR==1) {for(i=2;i<=NF;i++) a[i]=$i;} \
        else {for(i=2;i<=NF;i++) if($i>0.001) print $1, a[i];}}' \
        result/otutab_mean.txt > result/alpha/otu_group_exist.txt
    head result/alpha/otu_group_exist.txt

## 7. Beta diversity

    mkdir -p result/beta/
    # Make OTU tree
    usearch -cluster_agg result/otus.fa -treeout result/otus.tree
    #Generate the bray_curtis distance matrix
    usearch -beta_div result/otutab.txt -tree result/otus.tree \
      -filename_prefix result/beta/ 


## 8. Taxonomy summary

    #2-column format OTU corresponding species annotation
    cut -f 1,4 result/otus.sintax \
      |sed 's/\td/\tk/;s/:/__/g;s/,/;/g;s/"//g;s/\/Chloroplast//' \
      > result/taxonomy2.txt
    head -n3 result/taxonomy2.txt

    #8-column format OTU corresponding species annotation
    awk 'BEGIN{OFS=FS="\t"}{delete a; a["k"]="Unassigned";a["p"]="Unassigned";a["c"]="Unassigned";a["o"]="Unassigned";a["f"]="Unassigned";a["g"]="Unassigned";a["s"]="Unassigned";\
      split($2,x,";");for(i in x){split(x[i],b,"__");a[b[1]]=b[2];} \
      print $1,a["k"],a["p"],a["c"],a["o"],a["f"],a["g"],a["s"];}' \
      result/taxonomy2.txt > temp/otus.tax
    sed 's/;/\t/g;s/.__//g;' temp/otus.tax|cut -f 1-8 | \
      sed '1 s/^/OTUID\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\n/' \
      > result/taxonomy.txt
    head -n3 result/taxonomy.txt

    #Statistical information on phylum, class, order, family, and genus
    mkdir -p result/tax
    for i in p c o f g;do
      usearch -sintax_summary result/otus.sintax \
      -otutabin result/otutab_rare.txt -rank ${i} \
      -output result/tax/sum_${i}.txt
    done
    sed -i 's/(//g;s/)//g;s/\"//g;s/\#//g;s/\/Chloroplast//g' result/tax/sum_*.txt
    # List all files
    ls -sh result/tax/sum_*.txt
  head -n3 result/tax/sum_g.txt


