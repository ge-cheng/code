
library(limma)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(ggpubr)
library(Rmisc)
library(reshape2)

setwd("/Users/furongtang/Downloads/98panCancer/21.CIBERSORT")      #???ù???Ŀ¼
gene="WDCP"                               #????????

rt=read.table("symbol.CHOL.txt",sep="\t",header=T,check.names=F)
rt=rt[,-c(2,3)] #去掉2、3列这是之前第4节多输出的列
colnames(rt)[1]<-"Ensembl_ID"  #修改第一列的列名为Ensembl_ID，到这一步就为第四节的教程结果一模一样了

#????һ??????ռ?˶??У?ȡ??ֵ
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)
#只保留癌症样品
group=sapply(strsplit(colnames(data),"\\-"),"[",4)
group=sapply(strsplit(group,""),"[",1)
group=gsub("2","1",group)
data=data[,group==0]


#读取cibersort数据
cibersort_raw <- read.table("CIBERSORT.result.txt",sep="\t", row.names = 1, header = T,check.names=F)
cibersort<-cibersort_raw %>% dplyr::filter(CancerType=="CHOL")


#取交集
sameSample=intersect(colnames(data),row.names(cibersort))
data=data[,sameSample]

#分高表达、低表达组
dataL=data[,(data[gene,]<=median(data[gene,]))]
dataH=data[,(data[gene,]>median(data[gene,]))]


#重排样本顺序
cibersort<-cibersort[c(colnames(dataL),colnames(dataH)),]

cibersort_1<-cbind(cibersort,expression=c(rep("Low",length(colnames(dataL))),
                                          rep("High",length(colnames(dataH)))))

cibersort_1<-cbind(sample=row.names(cibersort_1),cibersort_1)


#reshape2包宽变长
cibersort_1 <-reshape2::melt(data = cibersort_1,
                   id.vars=c('sample','CancerType','expression'),#不变列
                   measure.vars=c(colnames(cibersort_1)[2:23]),#要合并成一列的列
                   variable.name='CellType',#合并列产生的新列名称
                   value.name='value')#合并列产生的值列的名称

#生成boxplot
p=ggboxplot(cibersort_1, x="CellType", y="value", color = "expression", 
            ylab=paste0("Cell Composition"),
            xlab="",)
p=p+rotate_x_text(60)
pdf(file="boxplot.pdf",width=8,height=6)    #建立画布
p+stat_compare_means(aes(group=expression),
                     method="wilcox.test",
                     symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", " ")),
                     label = "p.signif")
dev.off()



###############################
#小提琴图,不好看就用上面的boxplot图
###############################

#统计
Data_summary <- summarySE(cibersort_1, measurevar="value", groupvars=c("expression","CellType"))
head(Data_summary)


# # devtools安装语句：
# install.packages("devtools")
# # ggunchained安装语句： 
# library(devtools)
# install_github("JanCoUnchained/ggunchained")

library(ggunchained) 


# 这个是自备一个ggplot2的主题，可以自定义修改其中的参数
if(T){
  mytheme <- theme(plot.title = element_text(size = 12,color="black",hjust = 0.5),
                   axis.title = element_text(size = 12,color ="black"), 
                   axis.text = element_text(size= 12,color = "black"),
                   panel.grid.minor.y = element_blank(),
                   panel.grid.minor.x = element_blank(),
                   axis.text.x = element_text(angle = 45, hjust = 1 ),
                   panel.grid=element_blank(),
                   legend.position = "top",
                   legend.text = element_text(size= 12),
                   legend.title= element_text(size= 12)
  ) 
}


p<-ggplot(cibersort_1,aes(x=CellType,y=value,fill=expression))+geom_split_violin()
p


p<-ggplot(cibersort_1,aes(x=CellType,y=value,fill=expression))+
  geom_split_violin(trim= T,color="red",scale = "area") + #绘制分半的小提琴图
  geom_point(data = Data_summary,aes(x= CellType, y= value),pch=19,
             position=position_dodge(0.5),size= 1)+ #绘制均值为点图
  geom_errorbar(data = Data_summary,aes(ymin = value-ci, ymax= value+ci),
                width= 0.05,
                position= position_dodge(0.5),
                color="black",
                alpha = 0.8,
                size= 0.5) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00"))+ 
  labs(y=("Log2 expression"),x=NULL,title = "Split violin") + 
  theme_bw()+mytheme+
  stat_compare_means(aes(group = expression),
                     label = "p.signif",
                     method = "wilcox.test",
                     label.y = max(cibersort_1$value),
                     hide.ns = T)
p

ggsave(p,
       filename = "split_violin.pdf",
       height = 15,width = 16,units = "cm")












