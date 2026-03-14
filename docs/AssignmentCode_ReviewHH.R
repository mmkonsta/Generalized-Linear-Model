#Project Group 03 ########################################################################################################################################################


### Load the data ##############################################################
IB <- read.table("AssignmentIn2005, researchers Rac.txt",header = TRUE)
IB
#The dependent variable "seen" is binary. We will try to fit the model with logistic regression, so we can avoid the problem with probability


# Review (HH): Logistic regression is the correct starting model because the response is Bernoulli: the reason isn't just to "avoid the problem with probability" but to model P(seen=1) with a binomial likelihood and a link that keeps fitted means in (0,1).


### Fit the logistic regression ################################################
IB_logit <- glm(seen~W+C+CW, data= IB ,family = binomial(link="logit"))      #logit[P(seen|W,C,CW)]=βο+β1*W+β2*C+β3*CW=ln{[P(seen=1|W,C,CW)/[P(seen=0|W,C,CW)]}
summary(IB_logit)


# Review (HH): This is the primary confirmatory model for the assignment. The key missing inferential target here is the joint null H0: β1=β2=β3=0, basically whether Stroop scores jointly explain "seen".
# Review (HH): The direct Likelihood Ratio comparison of this full model with the intercept-only model is χ^2_3 ≈ 0.491 with p ≈ 0.921, so these data provide essentially no evidence for the stated hypothesis.


#Coefficients:
#               Pr(>|z|)
#(Intercept)    0.701
#W              0.600
#C              0.785
#CW             0.745
#Warning 1 : All coefficient have large p-values => each predictor may not be contributing, given the others


# Review (HH): These are conditional one-at-a-time Wald tests given the other predictors: They are secondary and do not replace the primary joint test of all three Stroop variables together.


#Null deviance: 65.438  on 48  degrees of freedom
#Residual deviance: 64.946  on 45  degrees of freedom
#Warning 2 : The null model and the full model fit almost the same.


# Review (HH): This comment is directionally reasonable, but the formal way to state it is the global Likelihood Ratio test above: the small deviance reduction doesn't support the hypothesis that Stroop performance explains seen.


### Diagnostics of logit model #################################################
##### Significance tests #####

### Likelihood ratio test ###
#Ho:β1=0 vs H1:β1=!0 
IB_logit_W <- glm(seen~C+CW, data= IB ,family = binomial(link="logit"))
anova(IB_logit_W,IB_logit,test="Chisq")
#p_value=0.5963 > 0.05 => fail to reject Ho :β1=0 => W does not significanlty improve the model


# Review (HH): This is a valid 1-df conditional test for W given C and CW, but it's not the main assignment test.


#Ho:β2=0 vs H1:β2=!0 
IB_logit_C <- glm(seen~W+CW, data= IB ,family = binomial(link="logit"))
anova(IB_logit_C,IB_logit,test="Chisq")
#p_value=0.7854 > 0.05 => fail to reject Ho :β2=0 => C does not significanlty improve the model

#Ho:β3=0 vs H1:β3=!0 
IB_logit_CW <- glm(seen~W+C, data= IB ,family = binomial(link="logit"))
anova(IB_logit_CW,IB_logit,test="Chisq")
#p_value=0.7447 > 0.05 => fail to reject Ho :β3=0 => CW does not significanlty improve the model
#None of the variables improves the model.


# Review (HH): The stronger and cleaner conclusion is that the full three-variable model itself shows essentially no evidence against the null: this should be stated explicitly rather than only via three separate conditional tests.


### Wald test ###
library("aod")
wald.test(b=coef(IB_logit), Sigma=vcov(IB_logit), Terms=2) #Terms=2 => test for β1*W
#P(> X2) = 0.6 > 0.05 => fail to reject Ho :β1=0 => W does not significanlty improve the model

wald.test(b=coef(IB_logit), Sigma=vcov(IB_logit), Terms=3) #Terms=3 => test for β2*C
#P(> X2) = 0.79 > 0.05 => fail to reject Ho :β2=0 => C does not significanlty improve the model

wald.test(b=coef(IB_logit), Sigma=vcov(IB_logit), Terms=4) #Terms=2 => test for β3*CW
#P(> X2) = 0.75 > 0.05 => fail to reject Ho :β3=0 => CW does not significanlty improve the model
#As previous, none of the variables improves the model.


### Score test ###
anova(IB_logit_W, IB_logit, test = "Rao")
#Pr(>Chi)=0.5988 > 0.05 =>fail to reject Ho :β1=0 => W does not significanlty improve the model

anova(IB_logit_C, IB_logit, test = "Rao")
#Pr(>Chi)=0.7849 > 0.05 =>fail to reject Ho :β2=0 => C does not significanlty improve the model

anova(IB_logit_CW, IB_logit, test = "Rao")
#Pr(>Chi)=0.745  > 0.05 =>fail to reject Ho :β3=0 => CW does not significanlty improve the model
#As expected, none of the variables improve the model
#The results from these test is that the model probably is not good. Let's check it to be more sure


# Review (HH): Non-significant predictor tests do not imply that the model is "not good": they imply little evidence that these predictors explain the response in this sample. Predictor significance and model adequacy are different questions.


##### GOF ######
### Pearson Chi-Square ###
#Ho:the model fits the data
X2.lo <- sum(residuals(IB_logit, type="pearson")^2) # Pearson residuals squared sum
df.lo <- summary(IB_logit)$df.residual # Degrees of freedom
data.frame(X2s = X2.lo, df = df.lo, pvalue = pchisq(X2.lo, df.lo, lower.tail = FALSE))
#p_value=0.3150149 > 0.05 => fail to reject the null => there is no evidence of lack of fit


# Review (HH): For ungrouped Bernoulli data with continuous covariates, Pearson chi-square p-values are only rough approximations and should not be treated as decisive Goodness-of-fit evidence.


### Deviance ###
#Ho:the model fits the data
with(IB_logit, cbind(res.deviance = deviance, df = df.residual, p = pchisq(deviance, df.residual, lower.tail=FALSE)))
#p_value =0.027 < 0.05 => reject the null => there is evidence of lack of fit of the model
#One method (Pearson) suggest there is no evidence of lack of fit and the other method suggest that the model does not represent the data


# Review (HH): This apparent conflict is one reason these omnibus Goodness-of-fit chi-square calibrations should be used cautiously here: they are in no way strong grounds for model selection in ungrouped Bernoulli data.


### Hosmer-Lemeshow test ###
#With continuous regressors this test is better


# Review (HH): This isn't correct. Hosmer-Lemeshow is ad hoc and grouping-dependent; it's not inherently "better" or more reliable here.


#Ho:the model fits the data
library(glmtoolbox)
hltest(IB_logit)
#p_value= 0.53001 > 0.05 => fail to reject the null => the model fits the data well
#Overall goodness-of-fit tests suggest that the logistic model provides an adequate fit to the data.


# Review (HH): This overclaims what these tests show. At most, they don't give strong evidence of lack of fit; they don't establish that the model is adequate in any strong sense either.


##### Residuals ######
### Deviance residuals ###
#deviance residuals are defined as the signed square root of individual contribution to the deviance
res_deviance=residuals(IB_logit,type = "deviance")
res_deviance
#All deviance residuals lie in (-1.09,1.63) => |residuals|<2 =>no obs appears to be outlier


# Review (HH): |residual|<2 is only a rough heuristic. It doesn't prove there are no outliers and doesn't certify correct model specification either.



### Pearson residuals ###
res_pearson=residuals(IB_logit,type = "pearson")
res_pearson
#All pearson residuals lie in (-0.9,1.66) => |residuals|<2 =>no obs appears to be outlier


# Review (HH): I'd be careful here: small residuals are not a formal argument that there are no problematic observations.



### Plots of residual ###
#Pearson residual vs linear predictor#
plot(predict(IB_logit),res_pearson,xlab = "Linear predictor",ylab = "Pearson residuals",main = "Pearson residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rpear <- loess(res_pearson~predict(IB_logit))
lo.pred <- predict(loess.rpear, se=TRUE)
j <- order(predict(IB_logit))
lines(predict(IB_logit)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#No strong systematic pattern. The loess smooth remains close to zero for most of the range,
#suggesting that the model specification is generally adequate
#A slight increase on the right side of the plot, 
#however Pearson residuals showed no values > |2|, so this does not indicate a serious problem


# Review (HH): We have 49 Bernoulli observations here, these loess smooths are heuristic only. They can suggest patterns, but they can't be used to justify a strong adequacy claim.


#Deviance residuals vs linear predictor#
plot(predict(IB_logit),res_deviance,xlab = "Linear predictor",ylab = "Deviance residuals",main = "Deviance residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rdev <- loess(res_deviance~predict(IB_logit))
lo.pred <- predict(loess.rdev, se=TRUE)
j <- order(predict(IB_logit))
lines(predict(IB_logit)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#Same pattern the line remains mear zero and on the right side of the plot the increase is not problematic
#Deviance residuals showed no values > |2|

#Deviance residuals vs C#
plot(IB$C,res_deviance, xlab = "C",ylab = "Deviance residuals", main = "C vs Deviance residuals")
abline(h = 0, lty = 2, col = "grey")
loess.rdev.C <- loess(res_deviance~IB$C)
lo.pred.C <- predict(loess.rdev.C, se=TRUE)
j.C <- order(IB$C)
lines(IB$C[j.C], lo.pred.C$fit[j.C], col="blue", lwd=3)
lines(IB$C[j.C], lo.pred.C$fit[j.C] + 2*lo.pred.C$se.fit[j.C], lty=2, col="red")
lines(IB$C[j.C], lo.pred.C$fit[j.C] - 2*lo.pred.C$se.fit[j.C], lty=2, col="red")
#The loess curve fluctuate slghtly but stays close to 0 and does not show strong curvature.
#linear specification of C in the model is adequate


# Review (HH): "Adequate" is too strong from a loess residual plot alone: this plot only suggests no obvious misspecification for C.


#Deviance residuals vs CW#
plot(IB$CW,res_deviance, xlab = "CW",ylab = "Deviance residuals", main = "CW vs Deviance residuals")
abline(h = 0, lty = 2, col = "grey")
loess.rdev.CW <- loess(res_deviance~IB$CW)
lo.pred.CW <- predict(loess.rdev.CW, se=TRUE)
j.CW <- order(IB$CW)
lines(IB$CW[j.CW], lo.pred.CW$fit[j.CW], col="blue", lwd=3)
lines(IB$CW[j.CW], lo.pred.CW$fit[j.CW] + 2*lo.pred.CW$se.fit[j.CW], lty=2, col="red")
lines(IB$CW[j.CW], lo.pred.CW$fit[j.CW] - 2*lo.pred.CW$se.fit[j.CW], lty=2, col="red")
#The loess curve increases near the boundary, in the most part it remains close to 0
#linear specification of CW in the model is reasonable


# Review (HH): "Reasonable" is acceptable as a weak graphical impression, but it shouldn't be treated as a formal test.


#Deviance residuals vs W#
plot(IB$W,res_deviance, xlab = "W",ylab = "Deviance residuals", main = "W vs Deviance residuals")
abline(h = 0, lty = 2, col = "grey")
loess.rdev.W <- loess(res_deviance~IB$W)
lo.pred.W <- predict(loess.rdev.W, se=TRUE)
j.W <- order(IB$W)
lines(IB$W[j.W], lo.pred.W$fit[j.W], col="blue", lwd=3)
lines(IB$W[j.W], lo.pred.W$fit[j.W] + 2*lo.pred.W$se.fit[j.W], lty=2, col="red")
lines(IB$W[j.W], lo.pred.W$fit[j.W] - 2*lo.pred.W$se.fit[j.W], lty=2, col="red")
#The loess shows curvature and  could indicate nonlinearity in the predictor W


# Review (HH): If W^2 is added because of this residual plot, the later quadratic analysis becomes exploratory rather than confirmatory.


#Delta Chi-Square vs observation#
delta.chisq <- res_pearson^2 
i <- 1:length(delta.chisq) 
plot(i,delta.chisq, xlab = "Observation index", ylab = expression(Delta*chi^2),main = "Delta Chi-Square") 
top <- order(delta.chisq, decreasing=TRUE)[1:5]
text(top, delta.chisq[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 => no outliers


# Review (HH): These are contributions to the Pearson statistic, not direct influence measures. They do not by themselves establish absence of outliers or influential cases.

#Delta Deviance vs observation#
delta.dev <- res_deviance^2 
i <- 1:length(delta.dev) 
plot(i,delta.dev, xlab = "Observation index", ylab = expression(Delta*D),main = "Delta Deviance") 
top <- order(delta.dev, decreasing=TRUE)[1:5]
text(top, delta.dev[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 => there is no unsually dominant obs


# Review (HH): Same issue here: squared deviance residuals are deviance contributions, not a formal dominance or influence diagnostic.


#Cook's distance# 
cook <- cooks.distance(IB_logit)
i <- 1:length(cook) 
plot(i,cook, xlab = "Observation index", ylab = "Cook's Distance",main = "Cook's Distance") 
threshold <- 4/nrow(IB)
id <- which(cook > threshold)
text(id, cook[id], labels=id, pos=3, col="red")
#If Di > 4/49 =0.082, the obs i may be influential
#Obs 37 is around 0.15, which is above the thresold. This means that obs 37 may have some influence on the model estimates.
#However it is not extreme values. Overall, most cook's distance values are small, indicating that,
#the majority of the obs have little influece on the fitted model
#In general, these 3 diagnositcs showed that no obs strongly inlfuence the model


# Review (HH): Observation 37 is the largest Cook's distance here, but that doesn't imply a catastrophic influence problem. It is also inconsistent to note it exceeds the chosen heuristic and then conclude there are no influential observations.


#The diagnostics analysis showed not influential obs.
#Since W may show mild curvature, we will try a model with a quadratic term for W.


# Review (HH): The diagnostic summary is too strong. Also, moving to W^2 after looking at residuals is a post hoc exploratory step, so later inference on the quadratic model should be described as exploratory.



### Fit second logistic regression (adding quadratic W^2) ######################
IB_logit2 <- glm(seen~W+I(W^2)+C+CW, data= IB ,family = binomial(link="logit"))      #logit[P(seen|W,C,CW)]=βο+β1*W+β11*W^2+β2*C+β3*CW=ln{[P(seen=1|W,C,CW)/[P(seen=0|W,C,CW)]}
summary(IB_logit2)


# Review (HH): This model is exploratory because W^2 was introduced after residual inspection, not pre-specified in the original assignment question.
# Review (HH): W isn't centered before adding W^2, so the linear and quadratic coefficients are harder to interpret and more coding-dependent than necessary.


#Coefficients:
#              Estimate Std. Error z value Pr(>|z|)  
#(Intercept) -1.791e+01  1.038e+01  -1.725   0.0846 .
#W            3.586e-01  2.153e-01   1.665   0.0958 .
#I(W^2)      -1.901e-03  1.115e-03  -1.706   0.0880 .
#C            6.092e-04  2.872e-02   0.021   0.9831  
#CW           2.243e-02  4.630e-02   0.484   0.6280  
#W and W^2 are borderline significant with p_value=0.958 and p_value=0.0880 respectively
#This model seems slightly better than the previous with the deviance warning be same


# Review (HH): There's a typo for the p-value for W. It is about 0.0958, not 0.958.
# Review (HH): Any "better" claim here should be muted because the change was data-driven and the evidence for W^2 is not consistent across LR, Wald, and score tests.


### Diagnostics of second  logit model #########################################
##### Significance tests #####

### Likelihood ratio test ###
#Ho:β11=0 vs H1:β11=!0 
IB_logit2_W2 <- glm(seen~C+W+CW, data= IB ,family = binomial(link="logit"))
anova(IB_logit2_W2,IB_logit2,test="Chisq")
#p_value=0.03782 < 0.05 => reject Ho :β1=0 => W^2 improve the model drastically


# Review (HH): Typo here as well: The hypothesis label should refer to β11, not β1.
# Review (HH): To say "Drastically" can't be supported: Here LR gives p ≈ 0.038, but the corresponding Wald and score tests are about 0.088 and 0.092, which is weak and test-dependent evidence.


#Ho:β2=0 vs H1:β2=!0 
IB_logit2_C <- glm(seen~W+I(W^2)+CW, data= IB ,family = binomial(link="logit"))
anova(IB_logit2_C,IB_logit2,test="Chisq")
#p_value=0.0.9831 > 0.05 => fail to reject Ho :β2=0 => C does not improve the model, maybe we consider dropping it

#Ho:β3=0 vs H1:β3=!0 
IB_logit2_CW <- glm(seen~W+C+I(W^2), data= IB ,family = binomial(link="logit"))
anova(IB_logit2_CW,IB_logit2,test="Chisq")
#p_value=0.6262 > 0.05 => fail to reject Ho :β3=0 => CW does not significanlty improve the model, again large p_value not so extreme as before but removing CW could be an option
#Before dropping C or CW we will use some more tests to have a clearer idea.


# Review (HH): The more relevant exploratory question after adding curvature is whether the W-block (W, W^2) is jointly useful, not whether one can find a significant 1-df test for W^2 after model search.


### Wald test ###
library("aod")
wald.test(b=coef(IB_logit2), Sigma=vcov(IB_logit2), Terms=3) #Terms=3 => test for β11*W^2
#P(> X2) = 0.088 > 0.05 => this is borderline significant but fail to reject the null

wald.test(b=coef(IB_logit2), Sigma=vcov(IB_logit2), Terms=4) #Terms=4 => test for β2*C
#P(> X2) = 0.98 > 0.05 => fail to reject Ho :β2=0 => C does not improve the model

wald.test(b=coef(IB_logit2), Sigma=vcov(IB_logit2), Terms=5) #Terms=5 => test for β3*CW
#P(> X2) = 0.63 > 0.05 => fail to reject Ho :β3=0 => CW does not significanlty improve the model
#As previous dropping C ans CW could be an option

### Score test ###
anova(IB_logit2_W2, IB_logit2, test = "Rao")
#Pr(>Chi)=0.09159  > 0.05 =>bordline significance => W^2 makes no significant impact on the model according to Score test

anova(IB_logit2_C, IB_logit2, test = "Rao")
#Pr(>Chi)= 0.9831 > 0.05 =>fail to reject Ho :β2=0 => C does not improve the model

anova(IB_logit2_CW, IB_logit2, test = "Rao")
#Pr(>Chi)=0.6273  > 0.05 =>fail to reject Ho :β3=0 => CW does not significanlty improve the model
#The results from these test indicates that the variables C and CW should be dropped


# Review (HH): This conclusion is too aggressive for a post hoc selection path: It ignores the wider issue that the exploratory quadratic model itself isn't strongly supported.


##### GOF ######
### Pearson Chi-Square ###
#Ho:the model fits the data
X2.lo <- sum(residuals(IB_logit2, type="pearson")^2) # Pearson residuals squared sum
df.lo <- summary(IB_logit2)$df.residual # Degrees of freedom
data.frame(X2s = X2.lo, df = df.lo, pvalue = pchisq(X2.lo, df.lo, lower.tail = FALSE))
#p_value=0.3886296 > 0.05 => fail to reject the null => there is no evidence of lack of fit


# Review (HH): This should still be treated only as a rough diagnostic because the data are ungrouped Bernoulli observations.


### Deviance ###
#Ho:the model fits the data
with(IB_logit2, cbind(res.deviance = deviance, df = df.residual, p = pchisq(deviance, df.residual, lower.tail=FALSE)))
#p_value =0.04865665 < 0.05 => reject the null
#The Pearson test does not indicate lack of fit, whereas the deviance test suggest possible lack of fit


# Review (HH): This is another example that these chi-square Goodness-of-fit p-values are unstable here and shouldn't be used as the main basis for preferring this model.


### Hosmer-Lemeshow test ###
#With continuous regressors this test is more reliable


# Review (HH): This reliability claim isn't justified: Hosmer-Lemeshow remains grouping-dependent and weak as a model-selection tool.


#Ho:the model fits the data
library(glmtoolbox)
hltest(IB_logit2)
#p_value= 0.18869  > 0.05 =>fail to reject the null => there is no evidence of lack of fit
#Overall goodness-of-fit tests suggest that the second logistic model may provide an improved fit to the data


# Review (HH): This is overstated: These Goodness-of-fit results do not establish an improved fit in a strong sense, especially when the model was introduced after looking at the data.


##### Residuals ######
### Deviance residuals ###
res_deviance2=residuals(IB_logit2,type = "deviance")
res_deviance2
#\|residuals|<2 =>no obs appears to be outlier no observation is extremely poorly fitted by the model.


# Review (HH): Again, this is only a weak heuristic and not proof that there are no problematic observations.


### Pearson residuals ###
res_pearson2=residuals(IB_logit2,type = "pearson")
res_pearson2
#\|residuals|<2 => no obs is extremely poorly fitted by the model.

### Plots of residual ###
#Pearson residual vs linear predictor#
plot(predict(IB_logit2),res_pearson2,xlab = "Linear predictor",ylab = "Pearson residuals",main = "Pearson residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rpear <- loess(res_pearson2~predict(IB_logit2))
lo.pred <- predict(loess.rpear, se=TRUE)
j <- order(predict(IB_logit2))
lines(predict(IB_logit2)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit2)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit2)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#No strong systematic pattern. The loess smooth remains close to zero for most of the range,
#A slight increase on the right side of the plot, 
#however Pearson residuals showed no values > |2|, so this does not indicate a serious problem

#Deviance residuals vs linear predictor#
plot(predict(IB_logit2),res_deviance2,xlab = "Linear predictor",ylab = "Deviance residuals",main = "Deviance residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rdev <- loess(res_deviance2~predict(IB_logit2))
lo.pred <- predict(loess.rdev, se=TRUE)
j <- order(predict(IB_logit2))
lines(predict(IB_logit2)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit2)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit2)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#Same pattern the line remains near zero and on the right side of the plot the increase is not problematic
#Deviance residuals showed no values > |2|

#Deviance residuals vs W#
plot(IB$W,res_deviance2, xlab = "W",ylab = "Deviance residuals", main = "W vs Deviance residuals")
abline(h = 0, lty = 2, col = "grey")
loess.rdev.W <- loess(res_deviance2~IB$W)
lo.pred.W <- predict(loess.rdev.W, se=TRUE)
j.W <- order(IB$W)
lines(IB$W[j.W], lo.pred.W$fit[j.W], col="blue", lwd=3)
lines(IB$W[j.W], lo.pred.W$fit[j.W] + 2*lo.pred.W$se.fit[j.W], lty=2, col="red")
lines(IB$W[j.W], lo.pred.W$fit[j.W] - 2*lo.pred.W$se.fit[j.W], lty=2, col="red")
#After including the quadratic term the plot remained close to 0 without any curvature
#the quadratic term successfully captured the nonlinear pattern


# Review (HH): This is too strong: At most, the exploratory residual smooth looks less curved, that doesn't establish that the nonlinear pattern was truly captured.

#Delta Chi-Square vs observation#
delta.chisq <- res_pearson2^2 
i <- 1:length(delta.chisq) 
plot(i,delta.chisq, xlab = "Observation index", ylab = expression(Delta*chi^2),main = "Delta Chi-Square") 
top <- order(delta.chisq, decreasing=TRUE)[1:5]
text(top, delta.chisq[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 => some observations with larger residual contribution, but not extreme


# Review (HH): This still refers to contribution to Pearson X^2, not to influence on parameter estimates.


#Delta Deviance vs observation#
delta.dev <- res_deviance2^2 
i <- 1:length(delta.dev) 
plot(i,delta.dev, xlab = "Observation index", ylab = expression(Delta*D),main = "Delta Deviance") 
top <- order(delta.dev, decreasing=TRUE)[1:5]
text(top, delta.dev[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 => same

#Cook's distance#
cook <- cooks.distance(IB_logit2)
i <- 1:length(cook) 
plot(i,cook, xlab = "Observation index", ylab = "Cook's Distance",main = "Cook's Distance") 
threshold <- 4/nrow(IB)
id <- which(cook > threshold)
text(id, cook[id], labels=id, pos=3, col="red")
#If Di > 4/49 =0.082, the obs i may be influential
#Obs 37 is around 0.15, which is above the thresold. This means that obs 37 may have some influence on the model estimates.

#Since the curvature problem does not exists anymore the final model will be regarding dropping C or CW or both


# Review (HH): This begins a stepwise post hoc search over the same data: This means any later "final model" claim is therefore exploratory and should not be presented as the main confirmatory answer to the assignment.


### Fit third logistic regression (removing C) #################################
IB_logit3 <- glm(seen~W+I(W^2)+CW, data= IB ,family = binomial(link="logit"))      #logit[P(seen|W,W^2,WC)]=βο+β1*W+β11*W^2+β2*CW=ln{[P(seen=1|W,W^2,WC)/[P(seen=0|W,W^2,WC)]}
summary(IB_logit3)
#Coefficients:
#            Estimate Std. Error z value Pr(>|z|)  
#(Intercept) -17.918571  10.378739  -1.726   0.0843 
#W             0.359069   0.214201   1.676   0.0937 
#I(W^2)       -0.001903   0.001112  -1.712   0.0869 
#CW            0.022943   0.039486   0.581   0.5612  
#For W and W^2 nothing changed bordeline significance with p_values 0.0937 and 0.0869 respectively 
#CW not significant suggesting removing both C and CW may be better option
#Residual deviance: 60.634 => strong evidence tha C contributes nothing


# Review (HH): Residual deviance by itself doesn't test whether C contributes nothing. The relevant nested drop-C comparison above gave p ≈ 0.983, which is the actual evidence for removing C.


### Diagnostics of third  logit model #########################################
##### Significance tests #####

### Likelihood ratio test ###
#Ho:β11=0 vs H1:β11=!0 
IB_logit3_W2 <- glm(seen~W+CW, data= IB ,family = binomial(link="logit"))
anova(IB_logit3_W2,IB_logit3,test="Chisq")
#p_value=0.03622 < 0.05 => reject Ho: β11=0 => not a good idea to remove W^2 


# Review (HH): This remains only a 1-df Likelihood Ratio result in an exploratory model; the corresponding Wald and score tests below are still not below 0.05.

#Ho:β2=0 vs H1:β2=!0 
IB_logit3_CW <- glm(seen~W+I(W^2), data= IB ,family = binomial(link="logit"))
anova(IB_logit3_CW,IB_logit3,test="Chisq")
#p_value=0.5561 > 0.05 => fail to reject Ho :β2=0 => CW does not improve the model
#In this point the idea that the model: seen ~ W + W^2 is better, is becoming more apparent


# Review (HH): "More apparent" overstates the evidence. Even the reduced quadratic model is not globally significant against the null at the usual 0.05 level.

### Wald test ###
library("aod")
wald.test(b=coef(IB_logit3), Sigma=vcov(IB_logit3), Terms=3) #Terms=3 => test for β11*W^2
#P(> X2) = 0.087 > 0.05 => this is borderline significant but fail to reject the null

wald.test(b=coef(IB_logit3), Sigma=vcov(IB_logit3), Terms=4) #Terms=4 => test for β2*CW
#P(> X2) = 0.56 > 0.05 => fail to reject Ho :β3=0 => CW does not significanlty improve the model

### Score test ###
anova(IB_logit3_W2, IB_logit3, test = "Rao")
#Pr(>Chi)=0.09105  > 0.05 =>bordeline significance => W^2 makes borderline impact on the model according to Score test

anova(IB_logit3_CW, IB_logit3, test = "Rao")
#Pr(>Chi)= 0.5597 > 0.05  =>fail to reject Ho :β2=0 => CW does not improve the model

#The results from these test indicates that the variables CW should be dropped


# Review (HH): This is a data-driven deletion choice, not a confirmatory inference. The assignment question was already answered by the first model's global test.


##### GOF ######
### Pearson Chi-Square ###
#Ho:the model fits the data
X2.lo <- sum(residuals(IB_logit3, type="pearson")^2) 
df.lo <- summary(IB_logit3)$df.residual 
data.frame(X2s = X2.lo, df = df.lo, pvalue = pchisq(X2.lo, df.lo, lower.tail = FALSE))
#p_value=0.4299292 > 0.05 => fail to reject the null => there is no evidence of lack of fit


# Review (HH): Same caution applies: this should not be used as decisive evidence that the model fits.

### Deviance ###
#Ho:the model fits the data
with(IB_logit3, cbind(res.deviance = deviance, df = df.residual, p = pchisq(deviance, df.residual, lower.tail=FALSE)))
#p_value =0.05974793 > 0.05 => fail to reject the null
#In model 2 the deviance test was rejected


# Review (HH): Treating this movement across 0.05 as decisive isn't appropriate here; these Goodness-of-fit p-values are weak diagnostics for this data structure.

### Hosmer-Lemeshow test ###
#With continuous regressors this test is more reliable
# Review (HH): This statement remains unsupported.
#Ho:the model fits the data
library(glmtoolbox)
hltest(IB_logit3)
#p_value= 0.18872  > 0.05 =>fail tp reject the null => the model fits the data well
#Overall goodness-of-fit tests suggest that the third logistic model provides an adequate fit to the data


# Review (HH): "Adequate fit" is too strong here given the weakness of these omnibus Goodness-of-fit checks for ungrouped Bernoulli data.


##### Residuals ######
### Deviance residuals ###
res_deviance3=residuals(IB_logit3,type = "deviance")
res_deviance3
#\|residuals|<2 

### Pearson residuals ###
res_pearson3=residuals(IB_logit3,type = "pearson")
res_pearson3
#\|residuals|<2 

### Plots of residual ###
#Pearson residual vs linear predictor#
plot(predict(IB_logit3),res_pearson3,xlab = "Linear predictor",ylab = "Pearson residuals",main = "Pearson residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rpear <- loess(res_pearson3~predict(IB_logit3))
lo.pred <- predict(loess.rpear, se=TRUE)
j <- order(predict(IB_logit3))
lines(predict(IB_logit3)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit3)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit3)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#No strong systematic pattern. The loess smooth remains close to zero for most of the range,

#Deviance residuals vs linear predictor#
plot(predict(IB_logit3),res_deviance3,xlab = "Linear predictor",ylab = "Deviance residuals",main = "Deviance residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rdev <- loess(res_deviance3~predict(IB_logit3))
lo.pred <- predict(loess.rdev, se=TRUE)
j <- order(predict(IB_logit3))
lines(predict(IB_logit3)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit3)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit3)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#Same pattern the line remains near zero and on the right side of the plot the increase is not problematic
#Deviance residuals showed no values > |2|

#Delta Chi-Square vs observation#
delta.chisq <- res_pearson3^2 
i <- 1:length(delta.chisq) 
plot(i,delta.chisq, xlab = "Observation index", ylab = expression(Delta*chi^2),main = "Delta Chi-Square") 
top <- order(delta.chisq, decreasing=TRUE)[1:5]
text(top, delta.chisq[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 => some outliers but not extreme


# Review (HH): This isn't a formal outlier analysis; these are only contributions to Pearson X^2.

#Delta Deviance vs observation#
delta.dev <- res_deviance3^2 
i <- 1:length(delta.dev) 
plot(i,delta.dev, xlab = "Observation index", ylab = expression(Delta*D),main = "Delta Deviance") 
top <- order(delta.dev, decreasing=TRUE)[1:5]
text(top, delta.dev[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 => same

#Cook's distance#
cook <- cooks.distance(IB_logit3)
i <- 1:length(cook) 
plot(i,cook, xlab = "Observation index", ylab = "Cook's Distance",main = "Cook's Distance") 
threshold <- 4/nrow(IB)
id <- which(cook > threshold)
text(id, cook[id], labels=id, pos=3, col="red")
#If Di > 4/49 =0.082, the obs i may be influential
#Obs 37 is around 0.15, which is above the thresold. This means that obs 37 may have some influence on the model estimates.
#We will now try to remove C while keeping CW but we expect tha dropping both will be better.


# Review (HH): This continues the same stepwise search path. At this stage the analysis has shifted far from the original confirmatory question.


### Fit fourth logistic regression (removing CW) #################################
IB_logit4 <- glm(seen~W+I(W^2)+C, data= IB ,family = binomial(link="logit"))      #logit[P(seen|W,W^2,C)]=βο+β1*W+β11*W^2+β2*C=ln{[P(seen=1|W,W^2,C)/[P(seen=0|W,W^2,C)]}
summary(IB_logit4)
#Coefficients:
#             Pr(>|z|)  
#(Intercept)  0.0929 
#W            0.1013 
#I(W^2)       0.0939 
#C            0.7408  
#These suggest that neither C nor CW contributes significantly to the model


# Review (HH): CW isn't even in this model, so this comment overreaches beyond what this summary can show.


#Indicating that a simpler model including only W and W^2 may be preferable


# Review (HH): "Preferable" isn't established by this output alone: a coherent model-selection rule hasn't been specified.


### Diagnostics of fourth  logit model #########################################
##### Significance tests #####

### Likelihood ratio test ###
#Ho:β11=0 vs H1:β11=!0 
IB_logit4_W2 <- glm(seen~W+C, data= IB ,family = binomial(link="logit"))
anova(IB_logit4_W2,IB_logit4,test="Chisq")
#p_value=0.04086 < 0.05 => reject Ho: β11=0 => not a good idea to remove W^2 

#Ho:β2=0 vs H1:β2=!0 
IB_logit4_C <- glm(seen~W+I(W^2), data= IB ,family = binomial(link="logit"))
anova(IB_logit4_C,IB_logit4,test="Chisq")
#p_value=0.7405 > 0.05 => fail to reject Ho :β2=0 => C does not improve the model

### Wald test ###
library("aod")
wald.test(b=coef(IB_logit4), Sigma=vcov(IB_logit4), Terms=3) #Terms=3 => test for β11*W^2
#P(> X2) = 0.094 > 0.05 => this is borderline significant but fail to reject the null

wald.test(b=coef(IB_logit4), Sigma=vcov(IB_logit4), Terms=4) #Terms=4 => test for β2*C
#P(> X2) = 0.74 > 0.05 => fail to reject Ho :β3=0 => C does not improve the model

### Score test ###
anova(IB_logit4_W2, IB_logit4, test = "Rao")
#Pr(>Chi)=0.09219  > 0.05 =>bordeline significance => W^2 makes no significant impact on the model according to Score test

anova(IB_logit4_C, IB_logit4, test = "Rao")
#Pr(>Chi)= 0.7404 > 0.05 =>fail to reject Ho :β2=0 => C does not improve the model
#The results from these test indicates that the variables C should be dropped


##### GOF ######
### Pearson Chi-Square ###
#Ho:the model fits the data
X2.lo <- sum(residuals(IB_logit4, type="pearson")^2) 
df.lo <- summary(IB_logit4)$df.residual 
data.frame(X2s = X2.lo, df = df.lo, pvalue = pchisq(X2.lo, df.lo, lower.tail = FALSE))
#p_value=0.4161432 > 0.05 => fail to reject the null => the model fits the data well


# Review (HH): Again, this is too strong for a Pearson Goodness-of-fit p-value in ungrouped Bernoulli data.


### Deviance ###
#Ho:the model fits the data
with(IB_logit4, cbind(res.deviance = deviance, df = df.residual, p = pchisq(deviance, df.residual, lower.tail=FALSE)))
#res.deviance = 60.87075 not equal to df = 45
#p_value =0.0573569 > 0.05 => reject the null


# Review (HH): This interpretation is incorrect because 0.0573569 > 0.05, so this line should say fail to reject, even before the usual caution about this Goodness-of-fit test.

### Hosmer-Lemeshow test ###
#With continuous regressors this test is more reliable


# Review (HH): This remains unsupported.


#Ho:the model fits the data
library(glmtoolbox)
hltest(IB_logit4)
#p_value= 0.96803  > 0.05 =>fail reject the null => the model fits the data almost perfectly
#Overall according to H-L test the model is very good.


# Review (HH): A large Hosmer-Lemeshow p-value isn't evidence that the model is "almost perfectly" fit or "very good": it only fails to show obvious lack of fit by that ad hoc grouping procedure.


##### Residuals ######
### Deviance residuals ###
res_deviance4=residuals(IB_logit4,type = "deviance")
res_deviance4
#\|residuals|<2 

### Pearson residuals ###
res_pearson4=residuals(IB_logit4,type = "pearson")
res_pearson4
#\|residuals|<2 

### Plots of residual ###
#Pearson residual vs linear predictor#
plot(predict(IB_logit4),res_pearson4,xlab = "Linear predictor",ylab = "Pearson residuals",main = "Pearson residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rpear <- loess(res_pearson4~predict(IB_logit4))
lo.pred <- predict(loess.rpear, se=TRUE)
j <- order(predict(IB_logit4))
lines(predict(IB_logit4)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit4)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit4)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#No strong systematic pattern. The loess smooth remains close to zero for most of the range,

#Deviance residuals vs linear predictor#
plot(predict(IB_logit4),res_deviance4,xlab = "Linear predictor",ylab = "Deviance residuals",main = "Deviance residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rdev <- loess(res_deviance4~predict(IB_logit4))
lo.pred <- predict(loess.rdev, se=TRUE)
j <- order(predict(IB_logit4))
lines(predict(IB_logit4)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit4)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit4)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#Same pattern the line remains near zero and on the right side of the plot the increase is not problematic
#Deviance residuals showed no values > |2|

#Delta Chi-Square vs observation#
delta.chisq <- res_pearson4^2 
i <- 1:length(delta.chisq) 
plot(i,delta.chisq, xlab = "Observation index", ylab = expression(Delta*chi^2),main = "Delta Chi-Square") 
top <- order(delta.chisq, decreasing=TRUE)[1:5]
text(top, delta.chisq[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 

#Delta Deviance vs observation#
delta.dev <- res_deviance4^2 
i <- 1:length(delta.dev) 
plot(i,delta.dev, xlab = "Observation index", ylab = expression(Delta*D),main = "Delta Deviance") 
top <- order(delta.dev, decreasing=TRUE)[1:5]
text(top, delta.dev[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 

#Cook's distance#
cook <- cooks.distance(IB_logit4)
i <- 1:length(cook) 
plot(i,cook, xlab = "Observation index", ylab = "Cook's Distance",main = "Cook's Distance") 
threshold <- 4/nrow(IB)
id <- which(cook > threshold)
text(id, cook[id], labels=id, pos=3, col="red")
#If Di > 4/49 =0.082, the obs i may be influential
#Obs 37 is around 0.10, which is above the thresold. This means that obs 37 may have some influence on the model estimates.
#Now we will remove both of them





### Fit fifth logistic regression (removing CW and C) ##########################
IB_logit5 <- glm(seen~W+I(W^2), data= IB ,family = binomial(link="logit"))      #logit[P(seen|W,W^2)]=βο+β1*W+β11*W^2=ln{[P(seen=1|W,W^2)/[P(seen=0|W,W^2)]}
summary(IB_logit5)
#Coefficients:
#               Estimate Std. Error z value Pr(>|z|)  
#(Intercept) -16.939546  10.189857  -1.662   0.0964 .
#W             0.355141   0.213382   1.664   0.0960 .
#I(W^2)       -0.001854   0.001102  -1.682   0.0926 . 
#W and W^2 are moderate significant


# Review (HH): These p-values aren't conventionally significant at 0.05. "Moderate significant" overstates the evidence.


### Diagnostics of fifth  logit model #########################################
##### Significance tests #####

### Likelihood ratio test ###
#Ho:β11=0 vs H1:β11=!0 
IB_logit5_W2 <- glm(seen~W, data= IB ,family = binomial(link="logit"))
anova(IB_logit5_W2,IB_logit5,test="Chisq")
#p_value=0.03632 < 0.05 => reject Ho: β11=0 => not a good idea to remove W^2 


# Review (HH): This is still only a 1-df Likelihood Ratio result in a post hoc model. The more relevant question is whether the selected quadratic model as a whole improves materially over the null; that global comparison is not significant at the usual 0.05 level.

### Wald test ###
library("aod")
wald.test(b=coef(IB_logit5), Sigma=vcov(IB_logit5), Terms=3) #Terms=2 => test for β11*W^2
#P(> X2) = 0.9831 > 0.05 => fail to reject the null


# Review (HH): This p-value is copied incorrectly. The Wald p-value for I(W^2) here is about 0.093, not 0.9831.

### Score test ###
anova(IB_logit5_W2, IB_logit5, test = "Rao")
#Pr(>Chi)=0.08825  > 0.05 =>bordeline significance => W^2 makes no significant impact on the model according to Score test


# Review (HH): The LR/Wald/score disagreement here is exactly why the evidence for W^2 should be described as weak and unstable rather than decisive.


##### GOF ######
### Pearson Chi-Square ###
#Ho:the model fits the data
X2.lo <- sum(residuals(IB_logit5, type="pearson")^2) 
df.lo <- summary(IB_logit5)$df.residual 
data.frame(X2s = X2.lo, df = df.lo, pvalue = pchisq(X2.lo, df.lo, lower.tail = FALSE))
#p_value=0.45169 > 0.05 => fail to reject the null => the model fits the data well


# Review (HH): This is still only a rough diagnostic and not a strong justification for selecting this model.


### Deviance ###
#Ho:the model fits the data
with(IB_logit5, cbind(res.deviance = deviance, df = df.residual, p = pchisq(deviance, df.residual, lower.tail=FALSE)))
#p_value =0.06857452 > 0.05 => fail to reject the null

### Hosmer-Lemeshow test ###
#With continuous regressors this test is more reliable


# Review (HH): This claim remains unsupported.


#Ho:the model fits the data
library(glmtoolbox)
hltest(IB_logit5)
#p_value= 0.62602   > 0.05 =>fail to reject the null => the model fits the data adequately
#Overall  the model is very good.


# Review (HH): "Very good" is an overclaim. These Goodness-of-fit summaries don't turn an exploratory model into a well-supported explanatory result.


##### Residuals ######
### Deviance residuals ###
res_deviance5=residuals(IB_logit5,type = "deviance")
res_deviance5
#\|residuals|<2 

### Pearson residuals ###
res_pearson5=residuals(IB_logit5,type = "pearson")
res_pearson5
#\|residuals|<2 

### Plots of residual ###
#Pearson residual vs linear predictor#
plot(predict(IB_logit5),res_pearson5,xlab = "Linear predictor",ylab = "Pearson residuals",main = "Pearson residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rpear <- loess(res_pearson5~predict(IB_logit5))
lo.pred <- predict(loess.rpear, se=TRUE)
j <- order(predict(IB_logit5))
lines(predict(IB_logit5)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit5)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit5)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#No strong systematic pattern. The loess smooth remains close to zero for most of the range,

#Deviance residuals vs linear predictor#
plot(predict(IB_logit5),res_deviance5,xlab = "Linear predictor",ylab = "Deviance residuals",main = "Deviance residual vs Linear Predictor")
abline(h=0, lty=2, col="grey")
loess.rdev <- loess(res_deviance5~predict(IB_logit5))
lo.pred <- predict(loess.rdev, se=TRUE)
j <- order(predict(IB_logit5))
lines(predict(IB_logit5)[j], lo.pred$fit[j], col="blue", lwd=3)
lines(predict(IB_logit5)[j], lo.pred$fit[j] + 2*lo.pred$se.fit[j], lty=2, col="red")
lines(predict(IB_logit5)[j], lo.pred$fit[j] - 2*lo.pred$se.fit[j], lty=2, col="red")
#Same pattern the line remains near zero and on the right side of the plot the increase is not problematic
#Deviance residuals showed no values > |2|

#Delta Chi-Square vs observation#
delta.chisq <- res_pearson5^2 
i <- 1:length(delta.chisq) 
plot(i,delta.chisq, xlab = "Observation index", ylab = expression(Delta*chi^2),main = "Delta Chi-Square") 
top <- order(delta.chisq, decreasing=TRUE)[1:5]
text(top, delta.chisq[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 

#Delta Deviance vs observation#
delta.dev <- res_deviance5^2 
i <- 1:length(delta.dev) 
plot(i,delta.dev, xlab = "Observation index", ylab = expression(Delta*D),main = "Delta Deviance") 
top <- order(delta.dev, decreasing=TRUE)[1:5]
text(top, delta.dev[top], labels=top, pos=3, col="red")
#r|<2 => ΔXi < 4 

#Cook's distance#
cook <- cooks.distance(IB_logit5)
i <- 1:length(cook) 
plot(i,cook, xlab = "Observation index", ylab = "Cook's Distance",main = "Cook's Distance") 
threshold <- 4/nrow(IB)
id <- which(cook > threshold)
text(id, cook[id], labels=id, pos=3, col="red")
#If Di > 4/49 =0.082, the obs i may be influential
#Obs 37 is around 0.12, which is above the thresold. This means that obs 37 may have some influence on the model estimates.


# Review (HH): In this model, the largest Cook's distances are actually observations 34 and 35 rather than 37?


### Model selection & interpretation ############################################################
#The previous statistical analysis suggest model 5 is the best choice


# Review (HH): This conclusion is not justified by a coherent selection principle: Model 5 is exploratory, its global comparison with the null is not significant at the usual 0.05 level, and the AIC improvement over the null is negligible.


IB_logit5
summary(IB_logit5)
IB_logit5$coefficients
#Because the model contains both W and W^2, the effect of W is not constant
#So exp(β1) alone is not the full one unit odds ratio for W


# Review (HH): This point is correct and is the right way to qualify the interpretation of W in a quadratic logit model.


##### Confidence Intervals #####

### Profile-likelihood ###
confint(IB_logit5)
#W             0.011590730  8.444250e-01
#I(W^2)       -0.004360538 -8.901478e-05

### Wald ###
confint.default(IB_logit5)
#W            -0.063079721 0.7733626251
#I(W^2)       -0.004014089 0.0003066182


# Review (HH): The disagreement between profile-likelihood and Wald intervals here is another sign that the evidence for the quadratic effect is not particularly stable.


###### Exp coefficients ######
exp(IB_logit5$coefficients) 
#Intercept)         W               W^2
#4.397932e-08      1.426382e+00   9.981480e-01 
# e^βο             e^β1             e^β2


# Review (HH): In a model containing both W and W^2, exp(β1) is not a standalone one-unit odds ratio for W, and exp(β2) is not a standalone substantive effect.
# Review (HH): The intercept odds here are also not substantively meaningful because W=0 is outside the main data range and W was not centered.


##### OR CI #####
exp(cbind(OR=IB_logit5$coefficients, confint(IB_logit5)))
#OR                            2.5 %    97.5 %
#(Intercept) 4.397932e-08 2.319462e-18 0.6115183
#W           1.426382e+00 1.011658e+00 2.3266395
#I(W^2)      9.981480e-01 9.956490e-01 0.9999110
#For W: OR > 1 suggests higher odd as W increases
#For W^2: OR < 1 suggests negative curvature


# Review (HH): These interpretations are misleading in a quadratic model because the odds ratio for a one-unit increase in W depends on the current value of W.

##### OR for a 1-unit increase in W #####

#L(W)=β0+β1*W+β2*W^2
#L(W+1)=β0+β1*(W+1)+β2*(W+1)^2
#=>
#L(W+1)-L(W)=β1+β2(2*W+1)
#=>
#OR(W->W+1)=exp[β1+β2(2*W+1)]

# Review (HH): This derivation is correct. It's the appropriate way to express the one-unit odds ratio when both W and W^2 are present.

b <- coef(IB_logit5)
b0 <- b[1]
b1 <- b[2]
b2 <- b[3]
OR_1unit <- function(W){
  exp(b1+b2*(2*W+1))
}
#Example: W=50
OR_1unit(50)
#1.182835 





### Analysis with other link functions ##########################################


# Review (HH): This section isn't needed to answer the assignment's main question: At most, alternative links would be a sensitivity analysis after the main logistic conclusion.


### Creating the logloga ###
logloga <- function()                                                           # Creating log-log link function
{
  ## link log(-log(mu))=eta (eta is the linear predictor)
  linkfun <- function(mu) log(-log(mu))
  ## inverse link mu=exp(-exp(eta))
  linkinv <- function(eta) exp(-exp(eta))
  ## derivative of invlink wrt eta
  mu.eta <- function(eta) -exp(-exp(eta))*exp(eta)
  valideta <- function(eta) TRUE
  link <- "logloga"
  structure(list(linkfun = linkfun, linkinv = linkinv,
                 mu.eta = mu.eta, valideta = valideta, name = link),
            class = "link-glm")
}
loglogv <- logloga()
loglogv$linkfun(loglogv$linkinv(27)) ## check invertibility
library("numDeriv")
all.equal(grad(loglogv$linkinv,2),loglogv$mu.eta(2)) ## check derivative


# Review (HH): This custom link is not the standard log-log link from the course notes. The standard form is g(π)=-log[-log(π)] with inverse π=exp[-exp(-η)].
# Review (HH): Here, the inverse link decreases with η and mu.eta is negative, so the fitted "log-log" results below aren't trustworthy as a standard binary-response sensitivity analysis.


IB_logit5.logit <- IB_logit5
IB_logit5.probit <- glm(formula = seen ~ W + I(W^2), family = binomial(link = "probit"), data = IB)
IB_logit5.cloglog <- glm(formula = seen ~ W + I(W^2), family = binomial(link = cloglog), data = IB)
IB_logit5.loglogv <- glm(formula = seen ~ W + I(W^2), family = binomial(link = loglogv), data = IB)

summary(IB_logit5.logit)
summary(IB_logit5.probit)
summary(IB_logit5.cloglog)
summary(IB_logit5.loglogv)

#The IB_logit5.loglogv makes everything significant


# Review (HH): Because the custom log-log link above is coded incorrectly, this significance pattern shouldn't be interpreted.


#All others models follow a pattern of sings having positive W and negative W^2
#Deviances are very similar
#probit could be an option because agrees on sign pattern and has slightly more significant p_values from logit.


# Review (HH): Link-shopping does not rescue the lack of support for the original hypothesis: The main confirmatory result remains the first logistic model's global test, which showed no convincing evidence that Stroop performance explains "seen".
