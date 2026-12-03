args <- commandArgs(trailingOnly=FALSE)
file <- sub("^--file=", "", args[grepl("^--file=", args)][1])
source(file.path(dirname(file), "..", "common.R"))
# Fig. 3. Compact quantitative comparisons under a wider mechanism panel.
d<-load('response_obstruction')
a<-ggplot(d,aes(rho,y,colour=type,linetype=type))+geom_line(linewidth=.8)+
 scale_colour_manual(values=c('Coupling risk'=blue,'Response floor'=orange),guide='none')+scale_linetype_manual(values=c('Coupling risk'='solid','Response floor'='dashed'),guide='none')+
 annotate('text',x=.45,y=.32,label='Approximation risk',size=8/2.845,colour=blue)+annotate('text',x=.58,y=1.13,label='Response floor',size=8/2.845,colour=orange)+
 scale_x_continuous(breaks=c(0,.5,1),expand=expansion(mult=.025))+scale_y_continuous(limits=c(0,1.22),breaks=c(0,.5,1))+
 labs(x=expression(rho),y='Error / 0.245',title='Small risk retains a response mismatch',tag='a')
d<-load('stability_counterexample');d$model<-factor(d$model,levels=c('Pairwise','Full'))
b<-ggplot(d,aes(value,model,colour=model))+geom_vline(xintercept=0,linetype='dashed',colour=grey,linewidth=.4)+
 geom_segment(aes(x=0,xend=value,yend=model),linewidth=.65)+geom_point(size=2.5)+scale_colour_manual(values=c(Pairwise=orange,Full=blue),guide='none')+
 scale_x_continuous(limits=c(-.15,.25),breaks=c(-.1,0,.2))+scale_y_discrete(expand=expansion(add=.7))+
 labs(x='Leading eigenvalue (1/s)',y=NULL,title='Stability',tag='b')+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
d<-load('matched_outcomes');d$matching<-factor(d$matching,levels=c('Interval matching','Point matching'),labels=c('Interval','Point'));d$outcome<-factor(d$outcome,levels=c('Different outcomes','Same outcome'))
c<-ggplot(d,aes(percent,matching,fill=outcome))+geom_col(width=.48,position=position_stack(reverse=TRUE))+
 scale_fill_manual(values=c('Different outcomes'=orange,'Same outcome'='#DDE5EC'),labels=c('Different','Same'))+
 scale_x_continuous(limits=c(0,100),breaks=c(0,50,100),expand=expansion(mult=c(0,.025)))+
 scale_y_discrete(expand=expansion(add=.7))+labs(x='Matched comparisons (%)',y=NULL,title='Matched outcomes',tag='c')+
 theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
d<-subset(load('prediction_accuracy'),outcome=='Correct');d$method<-factor(d$method,levels=c('Feedback propagation','Coupling risk'),labels=c('Feedback','Risk'))
dd<-ggplot(d,aes(percent,method,colour=method))+geom_segment(aes(x=0,xend=percent,yend=method),colour='#DDE2E6',linewidth=.7)+geom_point(size=2.5)+
 scale_colour_manual(values=c(Feedback=teal,Risk=orange),guide='none')+scale_x_continuous(limits=c(0,110),breaks=c(0,50,100),expand=c(0,0))+
 scale_y_discrete(expand=expansion(add=.7))+labs(x='Correct predictions (%)',y=NULL,title='Prediction',tag='d')+
 theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
d<-load('certificate_budget_ratios')
e<-ggplot(d,aes(T,bound,colour=type,shape=type))+geom_hline(yintercept=1,linetype='dashed',colour=grey,linewidth=.45)+geom_line(linewidth=.7)+geom_point(size=2)+
 scale_colour_manual(values=c('Phase path'=purple,'Coupling risk'=teal),labels=c('Coupling','Path'))+scale_shape_manual(values=c('Phase path'=16,'Coupling risk'=17),labels=c('Coupling','Path'))+
 scale_x_log10(breaks=c(5,50,200))+scale_y_log10(limits=c(.006,15),breaks=c(.01,.1,1,10),labels=c('0.01','0.1','1','10'))+
 labs(x='Horizon (s)',y='Bound / budget',title='Error bounds',tag='e')
dd<-dd+theme(plot.margin=margin(6,8,4,10.512528))
a<-a+labs(title=NULL);b<-b+labs(title=NULL);dd<-dd+labs(title=NULL)+theme(plot.margin=margin(6,8,4,18.50224),plot.tag.position=c(.36,.85),plot.tag=element_text(size=13,face='bold',hjust=0,vjust=1));e<-e+labs(title='Regional bounds')
export(a+b+c+dd+e+plot_layout(design='AAB\nCDE',heights=c(1,1)),'Fig_3',98)
