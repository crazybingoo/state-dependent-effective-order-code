args <- commandArgs(trailingOnly=FALSE)
file <- sub("^--file=", "", args[grepl("^--file=", args)][1])
source(file.path(dirname(file), "..", "common.R"))
source(file.path(dirname(file), "..", "response_curves.R"))
read_result <- function(name) read.csv(file.path(ROOT, 'results', paste0(name, '.csv')))
d <- read_result('seeg_candidate_curves')
d$state <- factor(d$state,levels=c('low','high'),labels=c('Low synchrony','High synchrony'))
d$selected <- as.logical(d$selected)
stopifnot(all(is.finite(d$benefit_pct)),all(d$risk_over_C>=0))
v <- d[d$receiver_index == 10, ]
stopifnot(length(unique(v$record_code)) == 1, nrow(v) == 8, all(table(v$state, v$q) == 1))
example_label <- sprintf('%s, receiver %d', unique(v$record_code), unique(v$receiver_index))
a <- risk_plot(v,'a','Approximation risk') + labs(subtitle=example_label)
b <- benefit_plot(v,'b','Response support',legend=FALSE) + labs(subtitle=example_label)
p <- read_result('seeg_paired_orders')
p$joint_different<-as.logical(p$joint_different)
p$delta<-p$high_q-p$low_q
stopifnot(nrow(p)==328,sum(p$joint_different)==22)
p$stable<-p$joint_different & !is.na(p$bootstrap_joint_difference_fraction) & p$bootstrap_joint_difference_fraction>=.9
stopifnot(sum(p$stable)==4)
p<-p[order(p$participant_code,p$delta,p$record_code,p$receiver_index),]
p$x<-p$delta;p$y<-15-as.integer(sub('P','',p$participant_code))
# Pack every observation within its discrete patient/difference cell; no sampling.
for (ix in split(seq_len(nrow(p)),paste(p$participant_code,p$delta))) {
 n<-length(ix);nc<-min(12,n);nr<-ceiling(n/nc);j<-seq_len(n)-1
 p$x[ix]<-p$delta[ix]+((j%%nc)-(nc-1)/2)*.065
 p$y[ix]<-p$y[ix]+((j%/%nc)-(nr-1)/2)*.25
}
patients<-sprintf('P%02d',1:14)
counts<-vapply(patients,function(x)sum(p$participant_code==x),integer(1))
labs_y<-paste0(patients,'  (',counts,')')
c <- ggplot(p,aes(x,y))+
 geom_vline(xintercept=0,colour='#DDE1E5',linewidth=.3)+
 geom_point(data=p[!p$joint_different,],colour=grey,size=.9)+
 geom_point(data=p[p$joint_different & !p$stable,],colour=purple,size=1.05)+
 geom_point(data=p[p$stable,],shape=21,fill=purple,colour=ink,size=1.3,stroke=.35)+
 scale_x_continuous(breaks=-3:3,limits=c(-3.5,3.5),expand=c(0,0))+
 scale_y_continuous(breaks=14:1,labels=labs_y,limits=c(.5,14.5),expand=c(0,0))+
 labs(x='Order difference (high minus low synchrony)',y='Patient (paired records)',tag='c',
 title='Candidate orders across synchrony states',
 subtitle='328 paired receiver records; 22 jointly supported differences in 9 patients')+
 theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
# Text-only color/shape key is placed in a dedicated caption, away from observations.
c <- c+labs(caption='Purple: jointly supported difference; outlined: resampling retention >=90%; gray: other pairs')+
 theme(plot.caption=element_text(size=7.5,hjust=0,margin=margin(t=6)))
fig <- a+b+c+plot_layout(design='AB\nCC',heights=c(1,1.6),widths=c(1,1))
export(fig,'Fig_6',145)
