# testParscaleSkip.R ####
#
# Which entries of jParVect get no parscale determination, and why. A parscale
# is needed by the border search and the MLE; an entry that neither of them
# uses is not determined.
#
# Run from the repository root:
#   Rscript developmentTools/testParscaleSkip.R

source('funParmSpace.R')

ok <- 0
fail <- 0
check <- function(label,cond,detail=''){
	if(isTRUE(cond)){cat(sprintf('  ok   %s\n',label)); ok <<- ok+1}
	else{cat(sprintf('  FAIL %s%s\n',label,ifelse(nchar(detail)>0,paste0('\n       ',detail),''))); fail <<- fail+1}
}
show <- function(x){paste(names(x),x,sep='=',collapse=', ')}

parNames <- c('p.a[1]','p.b[1]')
resSigmaNames <- c('s_X_gdp_X_gdp','s_X_pop_X_pop')

cat('without the MLE\n')
reason <- funParscaleSkipReason(parNames,resSigmaNames,externalRangeParmNames='p.b[1]',skipParMLE=TRUE)
check('one entry per parameter and residual variance, named',
			identical(names(reason),c(parNames,resSigmaNames)),show(reason))
check('a parameter with an external range is skipped',reason['p.b[1]']=='skippedExternalRange',show(reason))
check('one without is determined, the border search needs it',is.na(reason['p.a[1]']),show(reason))
check('the residual variances are skipped, only the MLE uses them',
			all(reason[resSigmaNames]%in%'skippedNoMLE'),show(reason))

cat('with the MLE\n')
reason <- funParscaleSkipReason(parNames,resSigmaNames,externalRangeParmNames='p.b[1]',skipParMLE=FALSE)
check('everything is determined',all(is.na(reason)),show(reason))

cat(sprintf('\n%d ok, %d failed\n',ok,fail))
if(fail>0){
	stop('the parscales skipped are not the ones nothing uses\n')
}
