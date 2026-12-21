library("dplyr")
library("ggplot2")
library("sjPlot")
#library("nlme")
library("lmerTest") #switched to this as it uses lme4 and also provides p-values


subjects=read.csv("./forafnirunMFQ_anticipatory_compareCBTtoNot-corrected.txt",sep=" ")
df = subjects %>% group_by(Subj) %>% arrange(sinceFirstScan) %>% mutate(firstMFQ = smfq[1])
#lme11=lmer(smfq~sinceFirstScan*group+(1|Subj), data=df) to get notCBT first
df[df$group=="notCBT",]$group="aCBT"
df$group=factor(df$group, levels=c("aCBT","CBT"))  # non-BA reference regardless of locale sort order (C locale sorts CBT first)

cbt = df[df$group=="CBT",]
ggplot(cbt, aes(x=sinceFirstScan, y=Subj))+geom_line()+geom_point()
ggplot(df[df$group=="aCBT",], aes(x=sinceFirstScan, y=Subj, color=group))+geom_line()+geom_point()
ggplot(df, aes(x=sinceFirstScan, y=Subj, color=group))+geom_line()+geom_point()

df$Subj=as.factor(df$Subj)
dfplot=ggplot(data=df) + geom_line(mapping = aes(x=sinceFirstScan, y=smfq, colour=Subj))
dfplot

dfplot1=ggplot(data=df[df$group=="aCBT",]) + geom_line(mapping = aes(x=sinceFirstScan, y=smfq, colour=Subj))
dfplot2=ggplot(data=df[df$group=="CBT",]) + geom_line(mapping = aes(x=sinceFirstScan, y=smfq, colour=Subj))

#if I want side by side plots
#library("gridExtra")
#grid.arrange(dfplot1, dfplot2)
                             
#lme1=lme(fixed=smfq~sinceFirstScan*group, random=~1|Subj, data=df)
lme1=lmer(smfq~sinceFirstScan*group+(1|Subj), data=df)
summary(lme1)
confint(lme1)
tab_model(lme1) #sjplot
mfqp1=plot_model(lme1, type = "pred", terms=c('sinceFirstScan','group'),colors=c("darkgreen","purple"),title="")
mfqp1=mfqp1+xlab("Days since first scan")+ylab("Depressive Symptoms")+xlim(c(0,200))+ylim(c(-2,26))
mfqp1=mfqp1+ theme_classic(base_size=16) + theme(axis.text.x = element_text(angle=90))
dev.new()
mfqp1
ggsave("mfq_sincefirstscan.png",plot=last_plot())


firstRow = subjects %>% group_by(Subj) %>% arrange(sinceFirstScan)%>%slice(1)
meanFirstMFQ = mean(firstRow$smfq)
df = df %>% mutate(firstMFQMinusMeanFirstMFQ=firstMFQ - meanFirstMFQ)
df$sinceFirstScan=as.numeric(df$sinceFirstScan)
#lme2=lme(fixed=smfq~sinceFirstScan*group+firstMFQMinusMeanFirstMFQ, random=~1|Subj, data=df)
lme2=lmer(smfq~sinceFirstScan*group+firstMFQMinusMeanFirstMFQ+(1|Subj), data=df)

tab_model(lme2) #sjplot
mfqp1b=plot_model(lme2, type = "pred", terms=c('sinceFirstScan','group'),colors=c("darkgreen","purple"),title="")
mfqp1b=mfqp1b+xlab("Days since first scan")+ylab("Depressive Symptoms")+xlim(c(0,200))+ylim(c(-2,26))
mfqp1b=mfqp1b+ theme_classic(base_size=16) + theme(axis.text.x = element_text(angle=90))
mfqp1b

df2 = df
df2$firstMFQ[which(df2$Subj=="23810")] <- 13 
df2$firstMFQ[which(df2$Subj=="22892")] <- NA
df2$firstMFQ[which(df2$Subj=="23544")] <- 20


subjects2 = rbind(subjects, c("23810",13,0,"CBT",""),c("22892",NA,0,"notCBT",""),c("23544",20,0,"notCBT",""))
subjects2 = subjects2 %>% filter(Subj != "22892")
firstRow = subjects2 %>% group_by(Subj) %>% arrange(sinceFirstScan)%>%slice(1)
meanFirstMFQ = mean(as.numeric(firstRow$smfq))
df2 = df2 %>% filter(Subj != "22892")
df2 = df2 %>% mutate(firstMFQMinusMeanFirstMFQ=firstMFQ - meanFirstMFQ)
df2$sinceFirstScan=as.numeric(df2$sinceFirstScan)
#lme2=lme(fixed=smfq~sinceFirstScan*group+firstMFQMinusMeanFirstMFQ, random=~1|Subj, data=df2)
lme2=lmer(smfq~sinceFirstScan*group+firstMFQMinusMeanFirstMFQ+(1|Subj), data=df2)
tab_model(lme2,dv.labels =c("Depressive Symptoms")) #sjplot
mfqp2b=plot_model(lme2, type = "pred", terms=c('sinceFirstScan','group'),colors=c("darkgreen","purple"),title="")
mfqp2b=mfqp2b+xlab("Days since first scan")+ylab("Depressive Symptoms")+xlim(c(0,200))+ylim(c(-2,26))
mfqp2b=mfqp2b+ theme_classic(base_size=16) + theme(axis.text.x = element_text(angle=90))
mfqp2b
ggsave("mfq_sincefirstscan_ancova_replace_baseline_mfq.png",plot=last_plot())

lme3=lmer(smfq~sinceFirstScan*group+firstMFQMinusMeanFirstMFQ+(1+sinceFirstScan|Subj), data=df2)
tab_model(lme3,dv.labels =c("Depressive Symptoms")) #sjplot