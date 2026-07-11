data$label <- ifelse(data$adj.P.Val < 0.05 & abs(data$logFC) > 2,data$gene_symbol,"")
##手动选择单个标签
data$label[which(data$gene_symbol == "SPRY2")] <- "SPRY2"
##手动批量选择标签
plotdt  <- plotdt %>% mutate(label = ifelse(gene %in% c("CCL5","CCL3"),gene,""))
## 绘图
ggplot(plotdt, aes(x=avg_log2FC, y = -log10(p_val_adj),color = avg_log2FC,size = pct.1))+
  geom_point(alpha=0.85, size=1.5) + #使用散点图显示数据点，alpha表示点的透明度，size表示点的大小。
  scale_color_manual(values=c('brown','gray','steelblue')) + #设置点的颜色。
  xlim(c(-9, 9)) +  ##调整x轴的取值范围，可以根据max(abs(BRCA_Match_DEG$logFC))，获得差异基因最大值是多少，再进行取舍
  geom_vline(xintercept=c(-1.5,1.5),lty=4,col="black",lwd=0.8)+ #添加垂直辅助线到图表中，xintercept表示辅助线的位置，lty表示线的类型（虚线），col表示线的颜色，lwd表示线的粗细。
  geom_hline(yintercept = -log10(0.05), lty=4,col="black",lwd=0.8) + #添加平行辅助线
  labs(x="log2 (fold change)",y="-log10 (adj.P.Val)") +
  ggtitle("常规火山图") + 
  theme(plot.title = element_text(hjust = 0.5),legend.position="right",legend.title = element_blank())+
  geom_label_repel(data = plotdt, aes(label = label),##添加标签
                   size = 3,box.padding = unit(0.5, "lines"),
                   point.padding = unit(0.8, "lines"),
                   segment.color = "black",
                   show.legend = FALSE, max.overlaps = 10000)


library(ggpubr)
library(ggthemes)
df$group = 'ns'#添加一组
df$group[which((df$p_val <0.01)&(df$log2.fold.change.>0.25))]='Up'#上调基因
df$group[which((df$p_val <0.01)&(df$log2.fold.change.< -0.25))]='Down'#下调基因
df$label ='' #标记，用于后续显示基因名称
df <- df[order(df$p_val),]#排序
up <- head(df$X[which(df$group =='Up')],10)#挑选up10
down <- head(df$X[which(df$group =='Down')],10)#挑选down10
top10 <- c(as.character(up), as.character(down))
df$label[match(top10, df$X)] <- top10 #将up，down基因名添加在label这一列

df$padj <-  -log10(df$padj)#将P转化为-logp
ggscatter(df,
          x= 'log2FoldChange',
          y= 'padj',
          color = 'group',
          palette = c("#2f5688", "#BBBBBB","#CC0000"),
          size = 2,#点大小
          label = df$label,
          font.label = 10,#label字体大小
          repel = T,
          xlab="log2 (fold change)",
          ylab="-log10 (P_value)")+ theme_base()+
  geom_hline(yintercept = 1.30, linetype="dashed")+  #添加y轴线
  geom_vline(xintercept= c(-5,5), linetype="dashed")#添加x轴线