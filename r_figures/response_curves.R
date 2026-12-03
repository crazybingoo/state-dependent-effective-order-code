ink <- '#30343B'; blue <- '#3977AD'; orange <- '#D58B45'; purple <- '#8970AD'; grey <- '#B4BBC2'
theme_set(theme_classic(base_size=8,base_family='Helvetica')+theme(
 text=element_text(colour=ink),axis.text=element_text(colour=ink,size=7.5),
 axis.title=element_text(size=8),axis.line=element_line(linewidth=.3,colour=ink),
 axis.ticks=element_line(linewidth=.3,colour=ink),
 plot.title=element_text(size=10,face='bold',margin=margin(b=6)),
 plot.subtitle=element_text(size=7.5,margin=margin(b=6)),
 plot.tag=element_text(size=13,face='bold'),plot.tag.position=c(0,1),
 plot.margin=margin(8,8,6,8),legend.title=element_blank(),legend.text=element_text(size=7.5),
 legend.key.height=grid::unit(10,'pt'),legend.key.width=grid::unit(19,'pt'),
 legend.position='bottom',legend.justification='left'))
state_scales <- function() list(scale_colour_manual(values=c(blue,orange)),
 scale_shape_manual(values=c(16,17)),scale_linetype_manual(values=c('solid','dashed')))
risk_plot <- function(v,tag=NULL,title=NULL,legend=TRUE) {
 ggplot(v,aes(q,risk_over_C,colour=state,shape=state,linetype=state))+
 geom_hline(yintercept=.05,colour='#92989E',linetype='dashed',linewidth=.35)+
 geom_line(linewidth=.5)+geom_point(size=1.7)+
 geom_point(data=v[v$selected,],aes(q,risk_over_C),inherit.aes=FALSE,shape=1,size=3.1,stroke=.5,colour=ink)+
 state_scales()+scale_x_continuous(breaks=1:4,limits=c(.85,4.3))+
 scale_y_continuous(trans='sqrt',breaks=c(0,.05,.25,.5,1,1.5),labels=c('0','0.05','0.25','0.5','1','1.5'),limits=c(0,1.8),expand=expansion(mult=c(.035,.02)))+
 labs(x='Candidate order',y='Approximation risk / C\nSquare root scale',tag=tag,title=title)+
 theme(legend.position=if(legend)'bottom' else 'none')
}
benefit_plot <- function(v,tag=NULL,title=NULL,legend=TRUE) {
 ggplot(v,aes(q,benefit_pct,colour=state,shape=state,linetype=state))+
 geom_hline(yintercept=90,colour='#92989E',linetype='dashed',linewidth=.35)+
 geom_line(linewidth=.5)+geom_point(size=1.7)+
 geom_point(data=v[v$selected,],aes(q,benefit_pct),inherit.aes=FALSE,shape=1,size=3.1,stroke=.5,colour=ink)+
 state_scales()+scale_x_continuous(breaks=1:4,limits=c(.85,4.3))+
 scale_y_continuous(breaks=c(0,50,100),limits=c(-20,114),expand=c(0,0))+
 labs(x='Candidate order',y='Coupling benefit retained (%)',tag=tag,title=title)+
 theme(legend.position=if(legend)'bottom' else 'none')
}
