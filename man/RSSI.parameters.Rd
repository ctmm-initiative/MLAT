\name{RSSI.parameters}
\alias{RSSI.parameters}
\title{
Estimate Gamma distribution parameters across a range of Signal Strengths (RSSI)
}
\description{
Estimates the shape and rate parameters of a Gamma distribution across a 
range of signal strength values using a fitted Gamma generalized linear model (GLM).
The function generates a sequence of RSSI values spanning the observed RSSI range,
extended by a user-defined buffer, and obtains the corresponding 
estimated shape and mean parameters from the fitted calibration model.

The rate parameter is calculated from the estimated mean and shape parameters as:

\deqn{\text{Rate} = \frac{\text{Shape}}{\text{Mu}}}

where \eqn{\text{Mu}} is the estimated mean of the Gamma distribution.
}


\usage{
RSSI.parameters(model, buffer = 40)
}

\arguments{ \item{model}{ A fitted Gamma regression model to a calibration data used to estimate the distribution parameters.
The model must contain exactly one numeric predictor which is RSSI. }

\item{buffer}{ A numeric value specifying the amount by which 
to extend the observed RSSI range at both ends. Defaults to 40. } }

\details{ The RSSI sequence is generated at intervals of one unit, ranging from the minimum observed RSSI value minus \code{buffer} to the maximum observed RSSI value plus \code{buffer}.

The function uses \code{fitted()} with \code{dpar = "shape"} to obtain the estimated shape parameter and the default fitted mean to obtain the estimated mean parameter.

The function is intended for fitted models that support distributional parameter estimation through the \code{fitted()} method, such as models fitted using the \pkg{brms} package. }

\value{ A data frame containing the following columns:

\item{RSSI}{ A sequence of RSSI values at which the distribution parameters are estimated.
The column name corresponds to the RSSI covariate in the model. }

\item{Shape}{ The estimated shape parameter of the Gamma distribution. }

\item{Rate}{ The estimated rate parameter of the Gamma distribution, calculated as the shape parameter divided by the estimated mean. }

}

\references{
%% ~put references to the literature/web site here ~
}

\author{M. M. Masolele and C. H. Fleming}

\note{
%%  ~~further notes~~
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{ \code{\link[stats]{Gamma}}, \code{\link[stats]{glm}},
\code{\link[brms]{brm}}}

\examples{\donttest{
Load library and data
library(brms)
library(MLAT)
data("UHF")

# Add square distance 
UHF$Dist_sq<-UHF$Distance^2

Fit a gamma model to a calibration data
M1<-brm(bf(Dist_sq~s(RSSI,k=3,sp=1000,m=1),shape~RSSI),
family=brmsfamily(family="Gamma",link="log",link_shape="log"),
chains=4,iter=4000,warmup=1000,thin=1,
control = list(adapt_delta = 0.99,max_treedepth=25,stepsize=0.01),data=UHF)

Estimate shape and rate parameters from a fitted calibration model
Paramdf<-RSSI.parameters(model=M1,buffer=40)
}
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory (show via RShowDoc("KEYWORDS")):
% \keyword{ ~kwd1 }
% \keyword{ ~kwd2 }
% Use only one keyword per line.
% For non-standard keywords, use \concept instead of \keyword:
% \concept{ ~cpt1 }
% \concept{ ~cpt2 }
% Use only one concept per line.
