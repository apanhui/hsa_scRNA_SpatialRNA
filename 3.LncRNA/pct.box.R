library(ggplot2)
library(ggpubr)
library(reshape)

df = read.table("pct.data.xls",header=F,sep="\t",check.names = F,quote = "",comment.char = "",stringsAsFactors =F)
#df$V1[df$V1>9] = 9
df = df[df$V1>=0.1,]
df = df[df$V1<=0.55,]
#df$v1 = round(df$V1,2)
df$V2=factor(df$V2,levels=c("lncRNA","protein_coding"))
co = c("#FA8072","#4169E1")
names(co) = c("lncRNA","protein_coding")
co2=c("#EDA7A2","#7599F2")
names(co2)= c("lncRNA","protein_coding")
my_theme <- theme_bw()+theme(
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  panel.border = element_blank(),
  panel.background = element_blank(),
  #legend.position = "none",
  axis.text.x=element_text(hjust = 1,size=15),
  axis.text.y=element_text(size=15),
  axis.title.x = element_text(size=20),
  axis.title.y = element_text(size=20),
  axis.line.x = element_line(colour = "black", size = 1),
  axis.line.y = element_line(colour = "black", size = 1),
  axis.ticks = element_line(colour = "black", size = 1),
#  plot.title = element_text(hjust = 0.5,face = "bold",size = 25)
  )

#p = ggplot(df,aes(x=V2,y=V1,fill=V2,color=co))+geom_boxplot(outlier.colour = NA) +
p = ggplot(df,aes(x=V2,y=V1,fill=V2,color=V2))+geom_boxplot()+
#p = ggplot(df,aes(x=V2,y=V1,fill=V2))+geom_boxplot()+
	scale_fill_manual(values=co2) +
	scale_color_manual(values=co) +
#	xlim(0,9)+
	coord_flip()+
	stat_compare_means(aes(group=V2),method = "t.test",label = "p.format")+
	my_theme
ggsave(p,file="pct.box.pdf",width = 9, height = 2)
