library(ggplot2)

df = read.table("pct.data.xls",header=F,sep="\t",check.names = F,quote = "",comment.char = "",stringsAsFactors =F)
#df$v1 = round(df$V1,2)
df$V2=factor(df$V2,levels=c("lncRNA","protein_coding"))
co = c("#FA8072","#4169E1")
names(co) = c("lncRNA","protein_coding")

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

p = ggplot(df)+
	geom_density(aes(x=V1,fill=V2,color=V2),alpha=0.8)+
	scale_fill_manual(values=co)+
	scale_color_manual(values=co)+
	xlim(0.1,0.55)+
	labs(x="",y="density",fill="")+
	my_theme

ggsave(p,file="pct.density.pdf",width = 8, height = 4)
