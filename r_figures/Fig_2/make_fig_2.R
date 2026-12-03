args <- commandArgs(trailingOnly=FALSE)
file <- sub("^--file=", "", args[grepl("^--file=", args)][1])
source(file.path(dirname(file), "..", "common.R"))
# Fig. 2. The interval strip shares the concentration coordinate with the risk curves.
d<-load('analytical_risks')
a<-ggplot(d,aes(rho,risk,colour=type,linetype=type))+geom_hline(yintercept=.05,colour=grey,linetype='dotted',linewidth=.4)+geom_line(linewidth=.75)+
 scale_colour_manual(values=c('Order 2'=blue,'Order 3'=orange,Mismatched=grey),guide='none')+scale_linetype_manual(values=c('Order 2'='solid','Order 3'='solid',Mismatched='dashed'),guide='none')+
 annotate('text',x=.73,y=.286,label='Mismatched',size=7.5/2.845,colour=grey)+
 annotate('text',x=.74,y=.19,label='Order 2',size=7.5/2.845,colour=blue)+
 annotate('text',x=.29,y=.11,label='Order 3',size=7.5/2.845,colour=orange)+
 scale_x_continuous(limits=c(0,1),breaks=c(0,.5,1),expand=expansion(mult=.025))+scale_y_continuous(limits=c(0,.32),breaks=c(0,.1,.2,.3))+
 labs(x=expression(rho),y='Approximation risk',title='Projection risk',tag='a')
d<-load('order_intervals')
b<-ggplot(d)+geom_rect(aes(xmin=xmin,xmax=xmax,ymin=y-.22,ymax=y+.22,fill=fill),colour='white',linewidth=.5)+
 geom_text(aes(x=(xmin+xmax)/2,y=y,label=q),size=8/2.845,colour=ink)+scale_fill_identity()+
 scale_x_continuous(limits=c(0,1),breaks=c(0,.5,1),expand=expansion(mult=.025))+
 scale_y_continuous(limits=c(.6,2.4),breaks=c(1,2),labels=c('Control','Projection'),expand=c(0,0))+
 labs(x=expression(rho),y=NULL,title='Effective order',tag='b')+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
d<-load('recovery_by_condition')
ml<-c('Bridge + ARD','Held-out + ARD','Closed library + ARD','Support energy + ARD')
d$method<-factor(d$method,levels=ml)
cp<-function(n,tag,title){ggplot(subset(d,N==n),aes(xp,pct,colour=method,shape=method,linetype=method))+
 geom_line(linewidth=.55)+geom_point(size=1.8,stroke=.6)+
 scale_colour_manual(values=c(blue,orange,purple,grey))+scale_shape_manual(values=c(16,1,17,15))+scale_linetype_manual(values=c('solid','dashed','solid','dotted'))+
 scale_x_continuous(limits=c(.65,3.35),breaks=1:3,labels=c('0','0.0001','0.001'))+
 scale_y_continuous(limits=c(76,102),breaks=c(80,90,100))+
 labs(x='Noise amplitude',y='Correct recovery (%)',title=title,subtitle=paste0('N = ',format(n,big.mark=',')),tag=tag)+
 guides(colour=guide_legend(nrow=2,byrow=TRUE),shape=guide_legend(nrow=2,byrow=TRUE),linetype=guide_legend(nrow=2,byrow=TRUE))}
c1<-cp(2048,'c','Recovery across observations');c2<-cp(8192,NULL,NULL)
a<-a+labs(title=NULL)
c1$data<-rbind(c1$data,c2$data)
c1<-c1+labs(title=NULL,subtitle=NULL)+facet_wrap(~N,ncol=1,labeller=as_labeller(c('2048'='N = 2,048','8192'='N = 8,192')))+theme(panel.spacing.y=grid::unit(7,'pt'),strip.text=element_text(size=8,hjust=0,face='plain',margin=margin(t=3,b=4)),plot.margin=margin(6,8,4,8))
export(a+b+c1+plot_layout(design='AC\nBC',widths=c(1,1.1),guides='collect'),'Fig_2',94)
