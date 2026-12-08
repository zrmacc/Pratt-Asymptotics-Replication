# Plot the N=5000 size and power benchmark from saved summaries.
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,VECLIB_MAXIMUM_THREADS=1)
a<-commandArgs(TRUE);input<-if(length(a))a[1] else 'regular_benchmark_n5000_run2_20261009'
out<-if(length(a)>1)a[2] else 'regular_benchmark_n5000_nejm_bars_20261009'
stopifnot(!file.exists(out));dir.create(out,recursive=TRUE)
s<-read.csv(file.path(input,'summary.csv'));stopifnot(nrow(s)==56,all(s$n==5000),all(s$reps==20000))
methods<-c('Pratt-Wald','Pratt operational saddlepoint','Joint significance','Sobel')
s$method<-factor(s$method,levels=methods)
s$panel<-factor(s$alpha,levels=c(.05,.01),labels=c('alpha == 0.05','alpha == 0.01'))
s$eta_group<-factor(s$eta,levels=c(0,.5,1,1.5,2,2.5,3))
null<-s[s$eta==0,];nominal<-unique(null[c('panel','alpha')])
base<-ggplot2::theme_bw(base_size=10)+ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),panel.grid.major.x=ggplot2::element_blank(),strip.background=ggplot2::element_rect(fill='white'),legend.position='bottom',legend.text=ggplot2::element_text(size=9),plot.title=ggplot2::element_text(size=11,face='bold'),plot.margin=ggplot2::margin(6,8,6,8))
fill<-function()ggsci::scale_fill_nejm(name=NULL,drop=FALSE,breaks=methods,labels=c('Pratt-Wald','Plug-in saddlepoint','Joint significance','Sobel'))
fmt<-function(x)vapply(x,function(v)format(signif(v,3),trim=TRUE,scientific=FALSE),character(1))
pnull<-ggplot2::ggplot(null,ggplot2::aes(method,rate,fill=method))+
 ggplot2::geom_col(width=.72)+ggplot2::geom_errorbar(ggplot2::aes(ymin=lower,ymax=upper),width=.15,linewidth=.35)+
 ggplot2::geom_hline(data=nominal,ggplot2::aes(yintercept=alpha),inherit.aes=FALSE,linetype='dashed',linewidth=.4,color='grey40')+
 ggplot2::facet_wrap(~panel,nrow=1,scales='free_y',labeller=ggplot2::label_parsed)+fill()+
 ggplot2::scale_x_discrete(labels=c('Pratt-Wald','Plug-in\nsaddlepoint','Joint\nsignificance','Sobel'))+
 ggplot2::scale_y_continuous(limits=c(0,NA),labels=fmt,expand=ggplot2::expansion(mult=c(0,.12)))+
 ggplot2::labs(x=NULL,y='Type I error',title='Regular null')+base+ggplot2::theme(legend.position='none',axis.text.x=ggplot2::element_text(size=8))
dodge<-ggplot2::position_dodge(width=.82)
power<-ggplot2::ggplot(s,ggplot2::aes(eta_group,rate,fill=method,group=method))+
 ggplot2::geom_col(position=dodge,width=.78)+ggplot2::geom_errorbar(ggplot2::aes(ymin=lower,ymax=upper),position=dodge,width=.15,linewidth=.25)+
 ggplot2::facet_wrap(~panel,nrow=1,labeller=ggplot2::label_parsed)+fill()+
 ggplot2::scale_y_continuous(limits=c(0,1),labels=fmt,expand=ggplot2::expansion(mult=c(0,0)))+
 ggplot2::labs(x=expression(eta == sqrt(N)*beta[AB]),y='Power',title='Power benchmark')+base+
 ggplot2::guides(fill=ggplot2::guide_legend(nrow=2,byrow=TRUE))
legend<-cowplot::get_legend(power)
body<-cowplot::plot_grid(pnull,power+ggplot2::theme(legend.position='none'),ncol=1,rel_heights=c(1,1.1),align='v',axis='lr')
figure<-cowplot::plot_grid(body,legend,ncol=1,rel_heights=c(1,.10))
ggplot2::ggsave(file.path(out,'regular_benchmark_n5000_nejm_bars.pdf'),figure,width=9,height=7.3,bg='white')
ggplot2::ggsave(file.path(out,'regular_benchmark_n5000_nejm_bars.png'),figure,width=9,height=7.3,dpi=180,bg='white')
# Verify all bar heights and interval endpoints are exactly the saved summaries.
b0<-ggplot2::ggplot_build(pnull);b1<-ggplot2::ggplot_build(power)
stopifnot(nrow(b0$data[[1]])==8,nrow(b1$data[[1]])==56,
 isTRUE(all.equal(sort(b0$data[[1]]$y),sort(null$rate),tolerance=1e-14)),
 isTRUE(all.equal(sort(b1$data[[1]]$y),sort(s$rate),tolerance=1e-14)),
 isTRUE(all.equal(sort(b0$data[[2]]$ymin),sort(null$lower),tolerance=1e-14)),
 isTRUE(all.equal(sort(b1$data[[2]]$ymax),sort(s$upper),tolerance=1e-14)),
 isTRUE(all.equal(sort(b0$data[[2]]$ymax),sort(null$upper),tolerance=1e-14)),
 isTRUE(all.equal(sort(b1$data[[2]]$ymin),sort(s$lower),tolerance=1e-14)))
hex<-ggsci::pal_nejm()(4);stopifnot(setequal(toupper(unique(b1$data[[1]]$fill)),toupper(hex)))
write.csv(data.frame(method=methods,fill=hex),file.path(out,'palette.csv'),row.names=FALSE)
writeLines(c('PASS: bar heights and Wilson confidence limits match the saved summaries.',
             'PASS: bar colors match the NEJM palette.'), file.path(out, 'checks.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
