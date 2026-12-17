# testParscaleSearch.R ####
#
# funFindParScale has to find the step that moves the negative log likelihood by
# one for response shapes the model produces, not only for a response that grows
# from the default. The shapes here stand in for the model:
#
#   a default that is not at the optimum, so the likelihood first improves and
#   then worsens (Fossil energy gas.Initial extraction costs in FRIDA v3.1,
#   whose parscale came out NA and whose range fell back to the authors' range),
#   a parameter that only matters downwards,
#   runs that fail beyond some step,
#   and a parameter the likelihood does not see at all.
#
# Run from the repository root:  Rscript developmentTools/testParscaleSearch.R

source('funParmSpace.R')

ok <- 0
fail <- 0
check <- function(label,cond,detail=''){
	if(isTRUE(cond)){cat(sprintf('  ok   %s\n',label)); ok <<- ok+1}
	else{cat(sprintf('  FAIL %s%s\n',label,ifelse(nchar(detail)>0,paste0('\n       ',detail),'')))
		fail <<- fail+1}
}

failedRunNegLL <- 1.79769313486e308
responseTolerance <- 0.01
default <- 1.333e11
jParVect <- c(p=default)
sampleParms <- data.frame(Variable='p',Value=default)
baseNegLL <- 22627.444
# guess order 11 (an author range of 1e10 to 1e12), fallback sweep -7 to 12
ordersOfMagGuesses <- c(p=11)
ordersOfMagLimits <- array(c(-7,12),dim=c(1,2),dimnames=list('p',c('min','max')))

nCalls <- 0
useResponse <- function(dNegLL){
	nCalls <<- 0
	jnegLLikelihood.f <<- function(v){
		nCalls <<- nCalls+1
		d <- as.numeric(v[1])-default
		r <- dNegLL(d)
		if(is.na(r)){return(failedRunNegLL)}
		baseNegLL+r
	}
}
moves <- function(dNegLL,x){abs(dNegLL(x))}
searchBoth <- function(label,dNegLL,expectNA=FALSE){
	for(g in c(TRUE,FALSE)){
		useResponse(dNegLL)
		x <- suppressWarnings(funFindParScale(1,useOrdersOfMagGuesses=g))
		pass <- if(g){'guess pass'}else{'fallback sweep'}
		if(expectNA){
			check(sprintf('%s, %s: no parscale',label,pass),!is.finite(x),format(x))
		} else {
			check(sprintf('%s, %s: a step that moves the likelihood by one',label,pass),
						isTRUE(x>0)&&isTRUE(abs(moves(dNegLL,sign(x)*abs(x))-1)<responseTolerance|
																	abs(moves(dNegLL,-abs(x))-1)<responseTolerance),
						sprintf('step %s, response %s',format(x),format(moves(dNegLL,x))))
			check(sprintf('%s, %s: in at most 60 model runs',label,pass),nCalls<=60,
						sprintf('%d runs',nCalls))
		}
	}
}

# ---- a default off the optimum ####
# The response measured for the gas extraction costs in FRIDA v3.1 with stella
# 4.6: improves up to a step of about 1.3e8 (by 0.5), worsens beyond, moves by one
# at 3.46e8, by 22.9 at 1e9, 2606 at 1e10 and 89363 at 1e11, and runs fail at 1e12.
# Below 1e9 a parabola through these points, above it the measured values
# interpolated in log space.
cat('a default that is not at the optimum\n')
dip <- function(d){
	sapply(d,function(x){
		if(!is.finite(x)||abs(x)>=1e12){return(NA)}
		if(abs(x)<=1e9){return(3.13e-17*x*(x-2.55e8))}
		10^approx(log10(c(1e9,1e10,1e11,1e12)),log10(c(22.86,2606.4,89363,1e7)),log10(abs(x)))$y
	})
}
searchBoth('dip',dip)

# ---- a response that grows from the default ####
cat('a response that grows from the default\n')
searchBoth('quadratic',function(d){(d/3e8)^2})

# ---- a parameter that only matters downwards ####
cat('a parameter that only matters downwards\n')
searchBoth('downwards only',function(d){ifelse(d<0,(d/2e9)^2,0)})

# ---- runs that fail beyond a step ####
cat('runs that fail before the response reaches one\n')
failing <- function(d){ifelse(abs(d)>5e10,NA,(d/1e11)^2)}
for(g in c(TRUE,FALSE)){
	useResponse(failing)
	x <- suppressWarnings(funFindParScale(1,useOrdersOfMagGuesses=g))
	check(sprintf('%s: the largest step whose runs complete',if(g){'guess pass'}else{'fallback sweep'}),
				isTRUE(x>4e10&&x<=5e10),format(x))
}

# ---- a parameter the likelihood does not see ####
cat('a parameter the likelihood does not see\n')
searchBoth('insensitive',function(d){0*d},expectNA=TRUE)

cat(sprintf('\n%d passed, %d failed\n',ok,fail))
if(fail>0){
	quit(status=1)
}
