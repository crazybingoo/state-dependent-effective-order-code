args <- commandArgs(trailingOnly=FALSE)
file <- sub("^--file=", "", args[grepl("^--file=", args)][1])
source(file.path(dirname(file), "..", "common.R"))
# Fig. 5: unequal top-panel widths make room for the risk curves; six tolerance
# facets replace the matrix, showing every existing order trajectory directly.
d<-load('hyperedge_counts');d$size<-factor(d$size)
a<-ggplot(d,aes(size,edges,fill=size))+geom_col(width=.56)+scale_fill_manual(values=c(blue,orange,purple),guide='none')+
  scale_y_continuous(limits=c(0,6000),breaks=c(0,3000,6000),labels=c('0','3,000','6,000'),expand=expansion(mult=c(0,.04)))+
  labs(x='Hyperedge size',y='Hyperedges',title='Contact topology',tag='a')
d<-subset(load('network_risks'),q<4);d$q<-factor(d$q);C<-12.799779136935099
b<-ggplot(d,aes(alpha,risk_fixed_reference,colour=q))+geom_hline(yintercept=.05,colour=grey,linetype='dashed',linewidth=.45)+
  geom_line(linewidth=.75)+geom_errorbar(aes(ymin=(monte_carlo_risk-2*monte_carlo_standard_error)/C,ymax=(monte_carlo_risk+2*monte_carlo_standard_error)/C),width=.11,linewidth=.4)+
  geom_point(aes(y=monte_carlo_risk/C,shape=q),size=2)+
  scale_colour_manual(values=c(teal,blue,orange),labels=c('Order 1','Order 2','Order 3'))+scale_shape_manual(values=c(16,17,15),labels=c('Order 1','Order 2','Order 3'))+
  scale_x_continuous(trans='log2',breaks=c(1,4,16,64))+scale_y_log10(breaks=c(1,1e-2,1e-4,1e-6,1e-8),labels=c('1','1e-2','1e-4','1e-6','1e-8'))+
  labs(x='State concentration',y='Approximation risk / C',title='Concentration lowers risk',tag='b')+guides(colour=guide_legend(nrow=1),shape=guide_legend(nrow=1))
d<-subset(load('network_orders'),normalization=='source_reference');d$tol<-factor(d$tolerance_ratio,levels=c(.001,.005,.01,.025,.05,.1),labels=c('0.1%','0.5%','1%','2.5%','5%','10%'));d$primary<-d$tolerance_ratio==.05
c<-ggplot(d,aes(alpha,q_epsilon,group=tol))+geom_line(aes(colour=primary),linewidth=.7)+geom_point(aes(colour=primary),size=2)+
  scale_colour_manual(values=c('FALSE'='#A2ABB5','TRUE'=blue),guide='none')+facet_wrap(~tol,nrow=1)+
  scale_x_continuous(trans='log2',breaks=c(1,8,64),expand=expansion(mult=.1))+
  scale_y_continuous(limits=c(.8,4.2),breaks=1:4)+
  labs(x='State concentration',y='Effective node order',title='Order falls across fixed tolerances',tag='c')+
  theme(panel.spacing=grid::unit(5,'pt'),axis.text.x=element_text(size=7))
a<-a+labs(title=NULL);b<-b+labs(title=NULL);c<-c+labs(title=NULL)
export(a+b+c+plot_layout(design='ABB\nCCC',heights=c(1.2,.85)),'Fig_5',132)
