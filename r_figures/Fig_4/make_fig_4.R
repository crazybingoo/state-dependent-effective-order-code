args <- commandArgs(trailingOnly=FALSE)
file <- sub("^--file=", "", args[grepl("^--file=", args)][1])
source(file.path(dirname(file), "..", "common.R"))
ml<-c(delete_q2='Deletion',projection_q2='Projection',response_q2='Response')
condition<-function(d)paste0(d$n,ifelse(d$state==0,' small | ',' broad | '),ml[d$method])
d<-load('larger');d<-subset(d,method!='original_q4');lev<-rev(condition(d));d$label<-factor(condition(d),levels=lev)
dat<-load('network_metrics');dat$label<-factor(condition(dat),levels=lev)
dat$metric<-factor(dat$metric,levels=c('path','frequency','plv','moment','r_w1','max_gain_ratio'),labels=c('Phase\npath','Frequency','Phase\nlocking','Fourier\nmoment','Synchrony','Max.\ngain'))
a<-ggplot(dat,aes(metric,label,fill=pmin(2,pmax(-3,log10(pmax(ratio,1e-9))))))+geom_tile(colour='white',linewidth=.6)+
 geom_text(aes(label=ifelse(ratio<=1,'+','x')),size=3,colour=ink)+scale_fill_gradient2(low='#A9C7E0',mid='white',high='#DEA26A',midpoint=0,limits=c(-3,2),breaks=c(-3,-1,0,1,2),labels=c('0.001','0.1','1','10','100'),name='Error / budget',guide=guide_colourbar(display='rectangles'))+
 labs(x=NULL,y='Nodes / initial range / candidate',title='Dynamical errors across network sizes',tag='a')+
 theme(axis.line=element_blank(),axis.ticks=element_blank(),legend.position='right',legend.title=element_text(size=7),legend.key.height=grid::unit(15,'pt'),axis.text.y=element_text(size=6.8))
d$method<-factor(d$method,levels=names(ml));mc<-c(delete_q2=orange,projection_q2=blue,response_q2=purple)
b<-ggplot(d,aes(risk,label,colour=method))+geom_segment(aes(xend=upper,yend=label),colour='#C9CDD1',linewidth=.5)+geom_point(size=1.8)+geom_point(aes(x=upper),shape=2,size=1.8)+
 geom_vline(xintercept=.05,linetype='dashed',colour=grey)+scale_x_log10(breaks=c(.001,.1,10,1000,1e5),labels=c('.001','.1','10','1k','100k'))+scale_colour_manual(values=mc,labels=ml,guide='none')+
 labs(x='Candidate approximation loss / C',y=NULL,title='Risk uncertainty',tag='b')+theme(axis.text.y=element_text(size=6.1))
d<-subset(load('network_traces'),time>0);d$method<-factor(d$method,levels=names(ml));d$state<-factor(d$state,levels=0:1,labels=c('Small','Broad'))
c<-ggplot(d,aes(time,pmax(path,1e-10),colour=method,linetype=state))+geom_line(linewidth=.5)+facet_wrap(~n,ncol=1,labeller=labeller(n=function(x)paste('N =',x)))+
 scale_colour_manual(values=mc,labels=ml)+scale_linetype_manual(values=c('solid','dashed'))+scale_x_log10(breaks=c(1,10,200))+scale_y_log10(breaks=c(1e-8,1e-4,1),labels=c('1e-8','1e-4','1'))+
 labs(x='Time (s)',y='Instantaneous phase chord error',title='Autonomous evolution',tag='c')+theme(legend.position='bottom',legend.text=element_text(size=6.2))+guides(colour=guide_legend(nrow=1),linetype=guide_legend(nrow=1))
a<-a+labs(title=NULL)
export(a+b+c+plot_layout(design='AA\nBC',heights=c(1.05,1.05)),'Fig_4',162)
