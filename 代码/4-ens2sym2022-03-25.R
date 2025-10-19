########################################################################################################
#TCGA FPKM数据处理 将ensembl数据库的ENSG编号转换成gene symbol
######################################################################################################
#清空右上角窗口的数据
rm(list=ls())
setwd("/Users/furongtang/Downloads/98panCancer/03") #换成自己的工作目录

#strings是“字符串”，Factors是“因子”。如名称通常是字符串，而指标是因子。
#如果在建立数据框的时候，将字符串设置为因子，那么数据名称就被“因子化”了。
options(stringsAsFactors = F)

#安装软件包rtracklayer，需要安装就运行下面四行代码，不要井号哦
# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("rtracklayer")

#导入人基因组注释文件
gtf<-rtracklayer::import('human.gtf')

#转换gtf为数据框
gtf_df <- as.data.frame(gtf)

require(dplyr)
require(tidyr)

#循环读取输入文件
fl <-list.files(pattern = ".tsv$") #只读取以.tsv 结尾的
files <- gsub("\\.htseq_fpkm.tsv", "", fl)   #切掉后缀.tsv，获得这些名称，为循环准备
files <- gsub("\\TCGA-", "", files)   #切掉前缀TCGA-，获得这些名称，为循环准备
files

#读取数据成数据框
#check.names = F 没有这个，病人id中的短线会变成点号
for (i in seq_along(files)){
  assign(files[i], read.table(fl[i], sep = '\t', header = TRUE, check.names = F))
}

#ens2sym
for (i in files){
  a <- get(i) %>% 
    tidyr::separate(Ensembl_ID,into = c("gene_id"),sep="\\.") #删去ENSEMBL中点号以后的部分
  b<-gtf_df %>% 
    dplyr::filter(is.na(transcript_id)==T) %>%  #取gtf_df中transcript_id为NA行
    dplyr::select(c(gene_name,gene_id,gene_biotype)) %>% #取gtf_df中gene_name,gene_id,gene_biotype列
    dplyr::inner_join(a,by ="gene_id") #根据与中"gene_id"都存在的信息合并两个数据框,
  write.table(b,file=paste0("symbol.",i,".txt"),sep="\t",quote=F,row.names=F)  #输出结果
}

length(b$gene_name) #检查b$gene_name长度
length(unique(b$gene_name)) #检查b$gene_name是否有重复
table(is.na(b$gene_name)) #检查b$gene_name是否有NA