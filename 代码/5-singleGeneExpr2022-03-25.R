########################################################################################################
#泛癌提取某个基因的表达
######################################################################################################
#清空右上角窗口的数据
rm(list=ls())
setwd("/Users/furongtang/Downloads/98panCancer/05.singleGeneExp") #换成自己的工作目录

#strings是“字符串”，Factors是“因子”。如名称通常是字符串，而指标是因子。
#如果在建立数据框的时候，将字符串设置为因子，那么数据名称就被“因子化”了。
options(stringsAsFactors = F)
require(dplyr)
require(tidyr)

#循环读取输入文件
fl <-list.files(pattern = ".txt$") #只读取以.txt 结尾的
files <- gsub("\\.txt", "", fl)   #切掉后缀.txt，获得这些名称，为循环准备
files <- gsub("symbol.", "", files)   #切掉前缀symbol.，获得这些名称，为循环准备
files

#批量读取数据成数据框
#check.names = F 没有这个，病人id中的短线会变成点号
for (i in seq_along(files)){
  assign(files[i], read.table(fl[i], sep = '\t', header = TRUE,check.names = F))
}

#设置基因
gene<-c("BRCA1")

#新建带行名的数据框，不带行名后面合并具有相同行名的列时会报错
e<-data.frame(row.names = c(gene,"Type","CancerType"))

#提取基因表达量
for (i in files){
  a <- get(i) #或者与i一样名称的数据框
  b<-a %>% 
    dplyr::filter(gene_name==gene) #取gene的表达数据 
  b<-b[,-(1:3)] #去掉不想关的前三列
  rownames(b)<-gene #命名行名为gene名
  #分对照组和癌症组
  screen=sapply(strsplit(colnames(b),"\\-"),"[",4)  #分割病人ID，取第四段
  screen=sapply(strsplit(screen,""),"[",1)  #进一步分割取第一段
  c<-data.frame() #创建数据框接受type和cancertype信息
  for (j in 1:length(screen)){
    if (identical(screen[j],"0")==T){ #等于0就代表是癌症样本
      c[1,j]="Tumor"
      print(c[1,j])
    }
    else{
      c[1,j]="Normal" #其他归为正常样本
      print(c[1,j])
    }
  }
  c[2,]<-rep(i,length(screen)) #生成type信息
  rownames(c)=c("Type","CancerType") #行命名
  colnames(c)=colnames(b) #列命名
  d<-rbind(b,c)  #合并行，条件为具有相同的列
  e<-cbind(e,d) #合并列，条件为具有相同的行
}
e<-as.data.frame(t(e)) #t为颠倒行列，然后再把矩阵改为数据框形式
e<-cbind(Id=rownames(e),e) #把e的行名，作为一列，加到e的第一列，Id为新列名
write.table(e,file="singleGeneExp.txt",sep="\t",quote=F,row.names=F,col.names = T)  #输出结果

