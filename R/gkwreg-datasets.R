#' Gasoline yield from crude oil
#'
#' Proportion of crude oil converted to gasoline after distillation and
#' fractionation, for 32 runs on ten crude oils.
#'
#' @format A data frame with 32 observations on 6 variables:
#' \describe{
#'   \item{yield}{numeric. Proportion of crude oil converted to gasoline, from
#'     0.028 to 0.457.}
#'   \item{gravity}{numeric. Crude oil gravity (degrees API).}
#'   \item{pressure}{numeric. Vapor pressure of the crude oil (psi).}
#'   \item{temp10}{numeric. Temperature (degrees F) at which 10\% of the
#'     crude oil has vaporized.}
#'   \item{temp}{numeric. Temperature (degrees F) at which all gasoline has
#'     vaporized.}
#'   \item{batch}{factor with levels `1` to `10`, one per crude oil, defined
#'     by the values of `gravity`, `pressure` and `temp10`. The factor
#'     carries treatment contrasts with level `10` as the reference.}
#' }
#'
#' @details
#' The three crude oil properties take only ten distinct combinations
#' (Daniel and Wood, 1971), which `batch` labels in increasing order of
#' `temp10`. Ferrari and Cribari-Neto (2004) model `yield` by beta regression
#' on `batch` and `temp`.
#'
#' @source
#' Prater (1956). The data frame is a copy of `GasolineYield` in package
#' \pkg{betareg} (Cribari-Neto and Zeileis, 2010), which is distributed under
#' GPL-2 | GPL-3.
#'
#' @references
#' Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R.
#' \emph{Journal of Statistical Software}, \strong{34}(2), 1--24.
#' \doi{10.18637/jss.v034.i02}
#'
#' Daniel, C., and Wood, F.S. (1971). \emph{Fitting Equations to Data}. New
#' York: John Wiley and Sons.
#'
#' Ferrari, S.L.P., and Cribari-Neto, F. (2004). Beta Regression for Modelling
#' Rates and Proportions. \emph{Journal of Applied Statistics}, \strong{31}(7),
#' 799--815.
#'
#' Prater, N.H. (1956). Estimate Gasoline Yields from Crudes.
#' \emph{Petroleum Refiner}, \strong{35}(5), 236--238.
#'
#' @examples
#' data(GasolineYield)
#'
#' # Kumaraswamy regression with a batch effect and the end-point temperature
#' fit <- gkwreg(yield ~ batch + temp, data = GasolineYield, family = "kw")
#' summary(fit)
"GasolineYield"


#' Household food expenditure and income
#'
#' Food expenditure, income and size of 38 households. The usual response is
#' the proportion of income spent on food, `food / income`.
#'
#' @format A data frame with 38 observations on 3 variables:
#' \describe{
#'   \item{food}{numeric. Household expenditure on food.}
#'   \item{income}{numeric. Household income.}
#'   \item{persons}{integer. Number of persons in the household, from 1 to 7.}
#' }
#'
#' @details
#' The proportion `food / income` ranges from 0.108 to 0.561. Ferrari and
#' Cribari-Neto (2004) model it by beta regression on `income` and `persons`.
#'
#' @source
#' Griffiths et al. (1993, Table 15.4). The data frame is a copy of
#' `FoodExpenditure` in package \pkg{betareg} (Cribari-Neto and Zeileis,
#' 2010), which is distributed under GPL-2 | GPL-3.
#'
#' @references
#' Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R.
#' \emph{Journal of Statistical Software}, \strong{34}(2), 1--24.
#' \doi{10.18637/jss.v034.i02}
#'
#' Ferrari, S.L.P., and Cribari-Neto, F. (2004). Beta Regression for Modelling
#' Rates and Proportions. \emph{Journal of Applied Statistics}, \strong{31}(7),
#' 799--815.
#'
#' Griffiths, W.E., Hill, R.C., and Judge, G.G. (1993). \emph{Learning and
#' Practicing Econometrics}. New York: John Wiley and Sons.
#'
#' @examples
#' data(FoodExpenditure)
#'
#' # Share of income spent on food; household size also enters beta
#' fit <- gkwreg(I(food / income) ~ income + persons | persons,
#'   data = FoodExpenditure, family = "kw"
#' )
#' summary(fit)
"FoodExpenditure"


#' Imprecise probability judgments for two tasks
#'
#' Lower and upper probability judgments of 242 participants for one of two
#' events, summarized by their location and their difference.
#'
#' @format A data frame with 242 observations on 3 variables:
#' \describe{
#'   \item{task}{factor with levels `Boeing stock` and `Sunday weather`. The
#'     task of the participant.}
#'   \item{location}{numeric. Average of the lower estimate for the event not
#'     to occur and the upper estimate for the event to occur, from 0.02 to
#'     0.93.}
#'   \item{difference}{numeric. Difference between the lower and the upper
#'     estimate for the event to occur, from 0 to 1; 13 values are 0 or 1.}
#' }
#'
#' @details
#' The participants were first- or second-year psychology undergraduates.
#' They gave lower and upper probabilities for an event to occur and not to
#' occur: that Sunday is the hottest day of the coming week (see
#' \code{\link{WeatherTask}}) or that the Boeing stock rises more than those
#' of a list of 30 companies. Only `location` lies in the open interval
#' (0, 1) for all observations.
#'
#' @source
#' Smithson et al. (2011), supplementary material. The data frame is a copy
#' of `ImpreciseTask` in package \pkg{betareg} (Cribari-Neto and Zeileis,
#' 2010), which is distributed under GPL-2 | GPL-3.
#'
#' @references
#' Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R.
#' \emph{Journal of Statistical Software}, \strong{34}(2), 1--24.
#' \doi{10.18637/jss.v034.i02}
#'
#' Smithson, M., Merkle, E.C., and Verkuilen, J. (2011). Beta Regression Finite
#' Mixture Models of Polarization and Priming. \emph{Journal of Educational and
#' Behavioral Statistics}, \strong{36}(6), 804--831.
#' \doi{10.3102/1076998610396893}
#'
#' Smithson, M., and Segale, C. (2009). Partition Priming in Judgments of
#' Imprecise Probabilities. \emph{Journal of Statistical Theory and Practice},
#' \strong{3}(1), 169--181.
#'
#' @examples
#' data(ImpreciseTask)
#'
#' # Location of the judgment by task and imprecision
#' fit <- gkwreg(location ~ task * difference | task,
#'   data = ImpreciseTask, family = "kw"
#' )
#' summary(fit)
"ImpreciseTask"


#' Investments of adolescents in a myopic loss aversion experiment
#'
#' Average proportion of tokens invested in a lottery by 570 high-school
#' students or teams of two, under a short and a long evaluation horizon.
#'
#' @format A data frame with 570 observations on 7 variables:
#' \describe{
#'   \item{invest}{numeric. Proportion of tokens invested, averaged over the
#'     9 rounds, from 0 to 1; 8 values are 0 and 30 are 1.}
#'   \item{gender}{factor with levels `female`, `female/male` and `male`.
#'     Gender of the player or of the team.}
#'   \item{male}{factor with levels `no` and `yes`. Is at least one player
#'     male?}
#'   \item{age}{numeric. Age in years (team average), from 11.1 to 21.1.}
#'   \item{treatment}{factor with levels `long` and `short`. Evaluation
#'     horizon.}
#'   \item{grade}{factor with levels `6-8` and `10-12`. School grades of the
#'     players.}
#'   \item{arrangement}{factor with levels `single` and `team`.}
#' }
#'
#' @details
#' In each of 9 rounds a player could invest 0 to 100 tokens in a lottery
#' that returned 100 plus 2.5 times the investment with probability 1/3 and
#' 100 minus the investment with probability 2/3. The investment could be
#' changed in every round (`short`) or only in rounds 1, 4 and 7 (`long`).
#' The experiment took place in Schwaz and Innsbruck, Tyrol, Austria
#' (Glätzle-Rützler et al., 2015).
#'
#' \code{\link{gkwreg}} needs a response in the open interval (0, 1), so the
#' 38 observations with `invest` equal to 0 or 1 have to be excluded or
#' transformed.
#'
#' @source
#' Glätzle-Rützler et al. (2015); data collected by Matthias Sutter and
#' Daniela Glätzle-Rützler, Universität Innsbruck. The data frame is a copy
#' of `LossAversion` in package \pkg{betareg} (Cribari-Neto and Zeileis,
#' 2010), which is distributed under GPL-2 | GPL-3.
#'
#' @references
#' Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R.
#' \emph{Journal of Statistical Software}, \strong{34}(2), 1--24.
#' \doi{10.18637/jss.v034.i02}
#'
#' Glätzle-Rützler, D., Sutter, M., and Zeileis, A. (2015).
#' No Myopic Loss Aversion in Adolescents? – An Experimental Note.
#' \emph{Journal of Economic Behavior & Organization}, \strong{111}, 169--176.
#' \doi{10.1016/j.jebo.2014.12.021}
#'
#' Kosmidis, I., and Zeileis, A. (2026). Extended-Support Beta Regression for
#' \[0, 1\] Responses. \emph{Journal of the Royal Statistical Society C},
#' \strong{75}(1), 139--157.
#' \doi{10.1093/jrsssc/qlaf039}
#'
#' @examples
#' data(LossAversion)
#'
#' # Investments strictly between 0 and 1
#' fit <- gkwreg(
#'   invest ~ grade * (arrangement + age) + male | arrangement + male + grade,
#'   data = LossAversion, subset = invest > 0 & invest < 1, family = "kw"
#' )
#' summary(fit)
"LossAversion"


#' Confidence of mock jurors in their verdicts
#'
#' Confidence of 104 mock jurors in their verdict, by the verdict options
#' offered and the presence of conflicting testimonial evidence.
#'
#' @format A data frame with 104 observations on 3 variables:
#' \describe{
#'   \item{verdict}{factor with levels `two-option` (guilty or acquittal) and
#'     `three-option` (with the additional Scottish verdict "not proven"),
#'     with sum contrasts.}
#'   \item{conflict}{factor with levels `no` and `yes`, with sum contrasts.
#'     Was there conflicting testimonial evidence?}
#'   \item{confidence}{numeric. Confidence in the verdict on the unit
#'     interval, from 0.005 to 0.995.}
#' }
#'
#' @details
#' The jurors were first-year psychology students at The Australian National
#' University (Deady, 2004). Smithson and Verkuilen (2006) mapped the
#' confidence \eqn{c}, recorded from 0 to 100, to
#' \eqn{(103\,c/100 + 0.5)/104}. The coding of `conflict` follows the
#' \pkg{betareg} package, which reverses the labels given in Smithson and
#' Verkuilen (2006) so that they agree with the results reported there.
#'
#' @source
#' Deady (2004), as used in Smithson and Verkuilen (2006). The data frame is
#' a copy of `MockJurors` in package \pkg{betareg} (Cribari-Neto and Zeileis,
#' 2010), which is distributed under GPL-2 | GPL-3.
#'
#' @references
#' Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R.
#' \emph{Journal of Statistical Software}, \strong{34}(2), 1--24.
#' \doi{10.18637/jss.v034.i02}
#'
#' Deady, S. (2004). \emph{The Psychological Third Verdict: 'Not Proven' or
#' 'Not Willing to Make a Decision'?} Unpublished honors thesis, The Australian
#' National University, Canberra.
#'
#' Smithson, M., and Verkuilen, J. (2006). A Better Lemon Squeezer?
#' Maximum-Likelihood Regression with Beta-Distributed Dependent Variables.
#' \emph{Psychological Methods}, \strong{11}(1), 54--71.
#'
#' @examples
#' data(MockJurors)
#'
#' # Verdict options and conflicting evidence in both parameters
#' fit <- gkwreg(confidence ~ verdict * conflict | verdict * conflict,
#'   data = MockJurors, family = "kw"
#' )
#' summary(fit)
"MockJurors"


#' Reading accuracy, dyslexia and IQ
#'
#' Reading accuracy scores of 44 children, 19 of them dyslexic, with their
#' non-verbal IQ.
#'
#' @format A data frame with 44 observations on 4 variables:
#' \describe{
#'   \item{accuracy}{numeric. Reading accuracy score with values of 1 replaced
#'     by 0.99, from 0.459 to 0.99.}
#'   \item{dyslexia}{factor with levels `no` and `yes`, with sum contrasts.
#'     Is the child dyslexic?}
#'   \item{iq}{numeric. Non-verbal IQ as a z-score.}
#'   \item{accuracy1}{numeric. Reading accuracy score, from 0.459 to 1; 13
#'     values are 1.}
#' }
#'
#' @details
#' The data are from Pammer and Kevan (2004), with children from primary
#' schools in the Australian Capital Territory. Smithson and Verkuilen (2006)
#' scaled the test score to the unit interval (`accuracy1`) and replaced the
#' values of 1 by 0.99 (`accuracy`) for beta regression.
#'
#' @source
#' Pammer and Kevan (2004), as used in Smithson and Verkuilen (2006). The
#' data frame is a copy of `ReadingSkills` in package \pkg{betareg}
#' (Cribari-Neto and Zeileis, 2010), which is distributed under
#' GPL-2 | GPL-3.
#'
#' @references
#' Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R.
#' \emph{Journal of Statistical Software}, \strong{34}(2), 1--24.
#' \doi{10.18637/jss.v034.i02}
#'
#' Pammer, K., and Kevan, A. (2004). \emph{The Contribution of Visual
#' Sensitivity, Phonological Processing and Non-Verbal IQ to Children's
#' Reading}. Unpublished manuscript, The Australian National University,
#' Canberra.
#'
#' Smithson, M., and Verkuilen, J. (2006). A Better Lemon Squeezer?
#' Maximum-Likelihood Regression with Beta-Distributed Dependent Variables.
#' \emph{Psychological Methods}, \strong{11}(1), 54--71.
#'
#' @examples
#' data(ReadingSkills)
#'
#' # Dyslexia by IQ interaction in alpha; main effects in beta
#' fit <- gkwreg(accuracy ~ dyslexia * iq | dyslexia + iq,
#'   data = ReadingSkills, family = "kw"
#' )
#' summary(fit)
"ReadingSkills"


#' Stress and anxiety scores
#'
#' Stress and anxiety scores of 166 nonclinical women in Townsville,
#' Queensland, Australia, on the unit interval.
#'
#' @format A data frame with 166 observations on 2 variables:
#' \describe{
#'   \item{stress}{numeric. Stress score, from 0.01 to 0.85.}
#'   \item{anxiety}{numeric. Anxiety score, from 0.01 to 0.69.}
#' }
#'
#' @details
#' Both scores come from the Depression Anxiety Stress Scales, which range
#' from 0 to 42, and were transformed to the open unit interval by Smithson
#' and Verkuilen (2006).
#'
#' @source
#' Smithson and Verkuilen (2006), supplementary material. The data frame is a
#' copy of `StressAnxiety` in package \pkg{betareg} (Cribari-Neto and
#' Zeileis, 2010), which is distributed under GPL-2 | GPL-3.
#'
#' @references
#' Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R.
#' \emph{Journal of Statistical Software}, \strong{34}(2), 1--24.
#' \doi{10.18637/jss.v034.i02}
#'
#' Smithson, M., and Verkuilen, J. (2006). A Better Lemon Squeezer?
#' Maximum-Likelihood Regression with Beta-Distributed Dependent Variables.
#' \emph{Psychological Methods}, \strong{11}(1), 54--71.
#'
#' @examples
#' data(StressAnxiety)
#'
#' # Anxiety as a function of stress, in both parameters
#' fit <- gkwreg(anxiety ~ stress | stress, data = StressAnxiety, family = "kw")
#' summary(fit)
"StressAnxiety"


#' Probability judgments in a weather task with priming
#'
#' Judged probability that Sunday is the hottest day of the coming week, for
#' 345 participants under two priming and two elicitation conditions.
#'
#' @format A data frame with 345 observations on 3 variables:
#' \describe{
#'   \item{priming}{factor with levels `two-fold` and `seven-fold`. Partition
#'     suggested by the wording of the question.}
#'   \item{eliciting}{factor with levels `precise` (one probability) and
#'     `imprecise` (a lower and an upper probability).}
#'   \item{agreement}{numeric. Judged probability, or the average of the
#'     lower and the upper probability, from 0.011 to 0.949.}
#' }
#'
#' @details
#' The participants were first- or second-year psychology undergraduates.
#' The `two-fold` question asked for the probability that the temperature at
#' Canberra airport on Sunday is higher than on every other day of the next
#' week; the `seven-fold` question asked for the probability that the highest
#' temperature of the week occurs on Sunday.
#'
#' @source
#' Smithson et al. (2011), supplementary material. The data frame is a copy
#' of `WeatherTask` in package \pkg{betareg} (Cribari-Neto and Zeileis,
#' 2010), which is distributed under GPL-2 | GPL-3.
#'
#' @references
#' Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R.
#' \emph{Journal of Statistical Software}, \strong{34}(2), 1--24.
#' \doi{10.18637/jss.v034.i02}
#'
#' Smithson, M., Merkle, E.C., and Verkuilen, J. (2011). Beta Regression Finite
#' Mixture Models of Polarization and Priming. \emph{Journal of Educational and
#' Behavioral Statistics}, \strong{36}(6), 804--831.
#' \doi{10.3102/1076998610396893}
#'
#' Smithson, M., and Segale, C. (2009). Partition Priming in Judgments of
#' Imprecise Probabilities. \emph{Journal of Statistical Theory and Practice},
#' \strong{3}(1), 169--181.
#'
#' @examples
#' data(WeatherTask)
#'
#' # Priming and elicitation effects in both parameters
#' fit <- gkwreg(agreement ~ priming + eliciting | priming + eliciting,
#'   data = WeatherTask, family = "kw"
#' )
#' summary(fit)
"WeatherTask"


#' Probability judgments in a car dealership task
#'
#' Judged probabilities of 155 participants for one of two questions about a
#' car dealership, with a need-for-closure score.
#'
#' @format A data frame with 155 observations on 3 variables:
#' \describe{
#'   \item{task}{factor with levels `Car` and `Salesperson`. The question
#'     asked.}
#'   \item{probability}{numeric. Judged probability, from 0.1 to 0.999.}
#'   \item{NFCCscale}{numeric. Combined score of the Need for Closure and
#'     Need for Certainty scales, from 1.75 to 4.57.}
#' }
#'
#' @details
#' The participants were undergraduates at The Australian National
#' University. The `Car` question asked for the probability that a customer
#' trades in a coupe; the `Salesperson` question for the probability that a
#' customer buys a car from one named salesperson out of four.
#'
#' @source
#' Smithson et al. (2011), supplementary material. The data frame is a copy
#' of `CarTask` in package \pkg{betareg} (Cribari-Neto and Zeileis, 2010),
#' which is distributed under GPL-2 | GPL-3.
#'
#' @references
#' Cribari-Neto, F., and Zeileis, A. (2010). Beta Regression in R.
#' \emph{Journal of Statistical Software}, \strong{34}(2), 1--24.
#' \doi{10.18637/jss.v034.i02}
#'
#' Smithson, M., Merkle, E.C., and Verkuilen, J. (2011). Beta Regression Finite
#' Mixture Models of Polarization and Priming. \emph{Journal of Educational and
#' Behavioral Statistics}, \strong{36}(6), 804--831.
#' \doi{10.3102/1076998610396893}
#'
#' Smithson, M., and Segale, C. (2009). Partition Priming in Judgments of
#' Imprecise Probabilities. \emph{Journal of Statistical Theory and Practice},
#' \strong{3}(1), 169--181.
#'
#' @examples
#' data(CarTask)
#'
#' # Task and need for closure in alpha; task in beta
#' fit <- gkwreg(probability ~ task + NFCCscale | task,
#'   data = CarTask, family = "kw"
#' )
#' summary(fit)
"CarTask"


#' Recovery rate of CD34+ cells in stem cell transplants
#'
#' Recovery rate of viable CD34+ cells after cryopreservation of peripheral
#' blood stem cells, for 239 patients who received an autologous transplant
#' after myeloablative chemotherapy, with age, gender and the chemotherapy
#' protocol used to mobilize the cells.
#'
#' @format A data frame with 239 observations on 5 variables:
#' \describe{
#'   \item{age}{integer. Age in years, from 18 to 71.}
#'   \item{gender}{factor with levels `F` (71 patients) and `M` (168
#'     patients).}
#'   \item{rcd}{numeric. Recovery rate: viable CD34+ cells after thawing
#'     over viable CD34+ cells before freezing, from 0.40 to 0.99. Two rates
#'     equal to 1 are recorded as 0.99.}
#'   \item{ageadj}{numeric. Adjusted age, `pmax(age - 40, 0)`.}
#'   \item{chemo}{numeric. Chemotherapy protocol: 0 for a 1-day protocol
#'     (130 patients), 1 for a 3-day protocol (109 patients). Patients
#'     mobilized with G-CSF only or other treatments are grouped by the
#'     number of days of treatment.}
#' }
#'
#' @details
#' The patients were treated between 2003 and 2008 at the Edmonton
#' Hematopoietic Stem Cell Lab, Cross Cancer Institute, Alberta Health
#' Services, Canada (Zhang, Qiu and Shi, 2016, Section 7.1). The study
#' enrolled 242 patients; 239 of them are in the data.
#'
#' @source
#' Zhang, Qiu and Shi (2016). The data frame is a copy of `sdac` in package
#' \pkg{simplexreg} (Zhang, Qiu and Shi, 2016), which is distributed under
#' GPL-2.
#'
#' @references
#' Yang, H., Acker, J.P., Cabuhat, M., Letcher, B., Larratt, L., and
#' McGann, L.E. (2005). Association of Post-Thaw Viable CD34+ Cells and
#' CFU-GM with Time to Hematopoietic Engraftment. \emph{Bone Marrow
#' Transplantation}, \strong{35}(9), 881--887. \doi{10.1038/sj.bmt.1704926}
#'
#' Zhang, P., Qiu, Z., and Shi, C. (2016). simplexreg: An R Package for
#' Regression Analysis of Proportional Data Using the Simplex Distribution.
#' \emph{Journal of Statistical Software}, \strong{71}(11), 1--21.
#' \doi{10.18637/jss.v071.i11}
#'
#' @examples
#' data(sdac)
#'
#' # Recovery rate by adjusted age and chemotherapy
#' fit <- gkwreg(rcd ~ ageadj + chemo, data = sdac, family = "kw")
#' summary(fit)
"sdac"


#' Decay of intraocular gas after retinal surgery
#'
#' Repeated measurements of the proportion of intraocular gas
#' (perfluoropropane, C3F8) remaining in the eyes of 31 patients after
#' vitrectomy. The gas was injected at one of three concentrations, and the
#' volume left was measured at follow-up visits over about three months.
#'
#' @format A data frame with 181 observations on 6 variables:
#' \describe{
#'   \item{Gas}{numeric. Volume of gas left, as a proportion of the
#'     injected volume, from 0.001 to 0.999.}
#'   \item{Time}{integer. Days after the injection, from 1 to 78.}
#'   \item{LogT}{numeric. `log(Time)`.}
#'   \item{LogT2}{numeric. `log(Time)^2`.}
#'   \item{Level}{numeric. Gas concentration: -1 for 15 percent, 0 for 20
#'     percent and 1 for 25 percent; constant within patient.}
#'   \item{ID}{factor with levels `1` to `31`. Patient, with 3 to 15
#'     measurements each.}
#' }
#'
#' @details
#' The measurements of one patient are not independent; \code{\link{gkwreg}}
#' treats all observations as independent. See \code{\link{estfun.gkwreg}} for
#' standard errors clustered by patient.
#'
#' @source
#' Meyers et al. (1992). The data frame is a copy of `retinal` in package
#' \pkg{simplexreg} (Zhang, Qiu and Shi, 2016), which is distributed under
#' GPL-2.
#'
#' @references
#' Meyers, S.M., Ambler, J.S., Tan, M., Werner, J.C., and Huang, S.S. (1992).
#' Variation of Perfluoropropane Disappearance After Vitrectomy. \emph{Retina},
#' \strong{12}(4), 359--363. \doi{10.1097/00006982-199212040-00012}
#'
#' Song, P.X.-K., and Tan, M. (2000). Marginal Models for Longitudinal Continuous
#' Proportional Data. \emph{Biometrics}, \strong{56}(2), 496--502.
#' \doi{10.1111/j.0006-341x.2000.00496.x}
#'
#' Song, P.X.-K., Qiu, Z., and Tan, M. (2004). Modelling Heterogeneous
#' Dispersion in Marginal Models for Longitudinal Proportional Data.
#' \emph{Biometrical Journal}, \strong{46}(5), 540--553.
#' \doi{10.1002/bimj.200110052}
#'
#' Zhang, P., Qiu, Z., and Shi, C. (2016). simplexreg: An R Package for
#' Regression Analysis of Proportional Data Using the Simplex Distribution.
#' \emph{Journal of Statistical Software}, \strong{71}(11), 1--21.
#' \doi{10.18637/jss.v071.i11}
#'
#' @examples
#' data(retinal)
#'
#' # Quadratic trend in log time and concentration level
#' fit <- gkwreg(Gas ~ LogT + LogT2 + Level | LogT,
#'   data = retinal, family = "kw"
#' )
#' summary(fit)
"retinal"
