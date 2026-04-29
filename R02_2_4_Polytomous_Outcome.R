# Polytomous Outcomes #############################################################################################

### Mental impairment ##########################################################

#Data come from a study of mental health for a random sample of adult
#residents of Alachua County, Florida. It relates mental impairment to two
#explanatory variables.

#Mental impairment (impair ) is the response variable with four categories:
#well (coded as 1), mild symptom formation (coded as 2), moderate
#symptom formation (coded as 3), impaired (coded as 4).

#The life events index (life) is a composite measure of the number and
#severity of important life events such as birth of child, new job, divorce, or
#death in family that occurred to the subject within the past 3 years.
#Socioeconomic status (ses) is measured here as binary with high coded as
#1, low coded as 0.

## Load the data
setwd("C:\\Users\\User\\Desktop\\R\\R_Lessons\\data")
impair <- read.table("17-mental.txt", header = T)
impair


## The model
#Instead of one logit, we create : J-1=4-1=3
#log(π1(χ)/π4(χ))=α1+β11*ses+β12*life
#log(π2(χ)/π4(χ))=α2+β21*ses+β22*life
#log(π3(χ)/π4(χ))=α3+β31*ses+β32*life
#where πj(x)=P(Y=j|x)
library(VGAM)
menim.mod1 = vglm(impair ~ ses+life,family=multinomial,data=impair)
summary(menim.mod1)
#              Estimate Std. Error z value Pr(>|z|)  
#(Intercept):α1   1.9027     1.1107   1.713   0.0867 .
#(Intercept):α2   1.2475     1.1039   1.130   0.2585  
#(Intercept):α3   1.2405     1.1543   1.075   0.2825  
#ses:β11          1.6063     1.0804   1.487   0.1371  
#ses:β21          1.3576     1.0144   1.338   0.1808  
#ses:β31         -0.3375     1.1354  -0.297   0.7663  
#life:β12        -0.5602     0.2190  -2.558   0.0105 *
#life:β22        -0.3316     0.1926  -1.722   0.0850 .
#life:β32        -0.2672     0.2073  -1.289   0.1975    =>each 1-unit increase in life multiplies the odds by 1-exp(-0.2672)
---
#Names of linear predictors: log(mu[,1]/mu[,4]), log(mu[,2]/mu[,4]), log(mu[,3]/mu[,4])
#Residual deviance: 96.6983 on 111 degrees of freedom
#Log-likelihood: -48.3491 on 111 degrees of freedom
#Number of Fisher scoring iterations: 4 
#Reference group is level  4  of the respon
  

## Coef() and confit() interpretation
coef(menim.mod1, matrix = TRUE) 
#                   Well-Impaired     Mild-Impaired     Moderate-Impaired
#                log(mu[,1]/mu[,4]) log(mu[,2]/mu[,4]) log(mu[,3]/mu[,4])
#(Intercept)         -1.9027122         -1.2474855         -1.2405027
#ses                 -1.6062861         -1.3575749          0.3374779
#life                 0.5601837          0.3316409          0.2671686 
confint(menim.mod1)  


## Evaluation of the multinomial model
#Does the model fit the data well?
#This is done by comparing: Predicted vs Observed



### Religious fundamentalism ###################################################
## Load the data
rere <- read.table("rere.txt", header = T)
rere
#                      y=Religious Beliefs
#       x=region    Fundamentalist         Moderate    Liberal    
#   1   Northeast        92(14%)           352(52%)     234(34%)    
#   2   Midwest          274(27%)          399(40%)     326(33%)       
#   3   South            739(44%)          536(32%)     412(24%)         
#   4   West/Mountain    192(20%)          423(44%)     355(37%) 
#The response variable religious beliefs is ordinal: Fundamentalist (coded as 1), Moderate (coded as 2) and Liberal (coded as 3).


## Model
#logit[P(y<j|x)]=αj+β1*r1+β2*r2+β3*r3
#with r1, r2 and r3 indicator variables for the regions Northeast, Midwest and South, respectively.
rere$r1=ifelse(rere$region==1,1,0)
rere$r2=ifelse(rere$region==2,1,0)
rere$r3=ifelse(rere$region==3,1,0)

rere.po<-vglm(cbind(Fundamentalist, Moderate, Liberal)~r1+r2+r3,family=cumulative(parallel=TRUE), data=rere)
summary(rere.po)
#              Estimate Std. Error z value Pr(>|z|)    
#(Intercept):1 -1.26182    0.06403 -19.706  < 2e-16 ***
#(Intercept):2  0.47285    0.06110   7.739 9.98e-15 ***
#r1            -0.06984    0.09303  -0.751  0.45286         # Northeast vs West/Mountain 
#r2             0.26878    0.08354   3.218  0.00129 **      # Midwest vs West/Mountain
#r3             0.88968    0.07570  11.752  < 2e-16 ***     # South vs West/Mountain
#  ---
#  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#Names of linear predictors: logitlink(P[Y<=1]),logitlink(P[Y<=2])
#Residual deviance: 98.0238 on 3 degrees of freedom
#Log-likelihood: -77.1583 on 3 degrees of freedom
#Number of Fisher scoring iterations: 5 
#Exponentiated coefficients:
#  r1        r2        r3 
#0.9325452 1.3083637 2.4343446 

#P(y<=1|Notheast)=P(y<=1|x=1) = 0.14 < 0.20=P(y<=1|West/Mountain)=P(y<=1|x=4)
#The effect of region depends on j. This is evidence against the proportional odds assumtpion


## Non-proportional odds model
#logit[P(y<j|x)]=αj+βj1*r1+βj2*r2+βj3*r3 , where β΄s depend on j
rere.npo<-vglm(cbind(Fundamentalist, Moderate, Liberal)~r1+r2+r3,family=cumulative, data=rere)
summary(rere.npo)
#                 Estimate Std. Error z value Pr(>|z|)    
#(Intercept):1   -1.39923    0.08058 -17.364  < 2e-16 ***
#(Intercept):2    0.54950    0.06666   8.244  < 2e-16 ***
#  r1:1          -0.45230    0.13809  -3.275  0.00106 ** # logitlink(P[Y<=1]) N-W    (r1:1=-0.45230, effect of N vs W on P(Y<=1=prob of being Fundamentalist  ))
#  r1:2           0.09100    0.10473   0.869  0.38491    # logitlink(P[Y<=2]) N-W
#  r2:1           0.42619    0.10734   3.970 7.18e-05 ***# logitlink(P[Y<=1]) M-W
#  r2:2           0.17534    0.09485   1.849  0.06451 .  # logitlink(P[Y<=2]) M-W
#  r3:1           1.15017    0.09435  12.191  < 2e-16 ***# logitlink(P[Y<=1]) S-W
#  r3:2           0.58017    0.08749   6.631 3.33e-11 ***# logitlink(P[Y<=2]) S-W
#Names of linear predictors: logitlink(P[Y<=1]), logitlink(P[Y<=2])
#Residual deviance: -6.641e-13 on 0 degrees of freedom
#Log-likelihood: -28.1464 on 0 degrees of freedom
#Number of Fisher scoring iterations: 5 
#Exponentiated coefficients:
#  r1:1      r1:2      r2:1      r2:2      r3:1      r3:2 
#0.6361633 1.0952679 1.5314080 1.1916554 3.1587443 1.7863486 
 

## Comparing both models: Likelihood ratio test
lrtest_vglm(rere.npo,rere.po)
#Model 1: cbind(Fundamentalist, Moderate, Liberal) ~ r1 + r2 + r3
#Model 2: cbind(Fundamentalist, Moderate, Liberal) ~ r1 + r2 + r3
#Df  LogLik Df  Chisq Pr(>Chisq)    
#1   0 -28.146                         
#2   3 -77.158  3 98.024  < 2.2e-16 ***


### Stem cell research #########################################################
## Load the data
stem <- read.table("stem.txt", header = T)
stem
#                       Definetely  Probably  Probably    Definitely
#                          Fund      Fund      Not Fund   Not Fund
#     religion      gender y1=DF     y2=PF       y3=PNF       y4=DNF
#1        1          0     21        52         24         15
#2        1          1     34        67         30         25    
#3        2          0     30        52         18         11
#4        2          1     41        83         23         14
#5        3          0     64        50         16         11
#6        3          1     58        63         15         12
#The model quantifies local association
#log([P(y<j|x)]/[P(y<j+1|x)])=ln(πj/πj+1)=αj + X^t*β
#Odds uses adjacent categories, whereas in cumulative logit model it
#uses entire response scale, so interpretations use local odds ratios
#instead of cumulative odds ratios.

#For gender g (1 = females, 0 = males) and religious beliefs treated
#quantitatively with r = (1, 2, 3), ACL model ln[πj/πj+1]= αj + β1r + β2g
#It is equivalent to BCL model ln[πj/π4]= α∗j + β1(4 − j)r + β2(4 − j)g


## ACL model
stem.adj<-vglm(cbind(y1,y2,y3,y4)~religion + gender,family=acat(reverse=TRUE, parallel=TRUE), data=stem)   #reverse=FALSE would model P(Y=j+1)/P(Y=j)
summary(stem.adj)
#Coefficients: 
#             Estimate Std. Error z value Pr(>|z|)    
#(Intercept):1 -0.95090    0.14259  -6.669 2.58e-11 ***
#(Intercept):2  0.55734    0.14509   3.841 0.000122 ***
#(Intercept):3 -0.10656    0.16475  -0.647 0.517765    
#religion       0.26681    0.04787   5.574 2.49e-08 ***
#gender        -0.01412    0.07671  -0.184 0.853953


## Data versus fitted values
stem
fitted(stem.adj)
#For moderates of both genders (r = 2), the estimated odds of definitely fund
#(j = 1) versus probably fund (j = 2) are e0.2668 = 1.31 times the estimated
#odds for fundamentalists (r = 1).

#Moreover, for moderates (r = 2), the estimated odds of definitely fund
#(j = 1) versus definitely not fund (j = 4) are e3·0.2668 = 2.23 times the
#estimated odds for fundamentalists (r = 1), for each gender.


## ACL model with nonproportional odds
stem.adj.npo<-vglm(cbind(y1,y2,y3,y4)~religion + gender,family=acat(reverse=TRUE, parallel=FALSE), data=stem)
summary(stem.adj.npo)
#             Estimate   Std. Error z value Pr(>|z|)    
#(Intercept):1 -1.24836    0.26216  -4.762 1.92e-06 ***
#(Intercept):2  0.47098    0.29017   1.623   0.1046    
#(Intercept):3  0.42741    0.38552   1.109   0.2676    
#religion:1     0.43820    0.10432   4.201 2.66e-05 ***loglink(P[Y=1]/P[Y=2])
#religion:2     0.25962    0.12887   2.015   0.0439 *  loglink(P[Y=2]/P[Y=3])
#religion:3     0.01192    0.17422   0.068   0.9454    loglink(P[Y=2]/P[Y=4])
#gender:1      -0.13683    0.16766  -0.816   0.4144    loglink(P[Y=1]/P[Y=2])
#gender:2       0.18707    0.20852   0.897   0.3696    lloglink(P[Y=2]/P[Y=3])
#gender:3      -0.16093    0.28064  -0.573   0.5663    
#Names of linear predictors: loglink(P[Y=1]/P[Y=2]), loglink(P[Y=2]/P[Y=3]), loglink(P[Y=3]/P[Y=4])
#Exponentiated coefficients:
#  religion:1 religion:2 religion:3   gender:1   gender:2   gender:3 
#1.5499096  1.2964379  1.0119944  0.8721154  1.2057087  0.8513516 
