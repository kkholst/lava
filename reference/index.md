# Package index

## Working with Influence Functions

Functions for working with Influence Functions

- [`IC(`*`<default>`*`)`](https://kkholst.github.io/lava/reference/IC.default.md)
  : Extract influence function from model object
- [`c(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/c.estimate.md)
  : Concatenate estimate objects
- [`c(`*`<summary.estimate>`*`)`](https://kkholst.github.io/lava/reference/c.summary.estimate.md)
  : Concatenate summary.estimate objects
- [`estimate(`*`<array>`*`)`](https://kkholst.github.io/lava/reference/estimate.array.md)
  : Estimate parameters and influence function.
- [`estimate(`*`<default>`*`)`](https://kkholst.github.io/lava/reference/estimate.default.md)
  : Influence function based inference
- [`estimate(`*`<glm>`*`)`](https://kkholst.github.io/lava/reference/estimate.glm.md)
  : Estimate method for GLM objects
- [`estimate(`*`<list>`*`)`](https://kkholst.github.io/lava/reference/estimate.list.md)
  : Estimate method for lists
- [`expectation()`](https://kkholst.github.io/lava/reference/expectation.md)
  : Mean of (estimated) function via g-computation
- [`iid()`](https://kkholst.github.io/lava/reference/iid.md) : Extract
  i.i.d. decomposition from model object
- [`merge(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/merge.estimate.md)
  : Merge estimate objects
- [`multinomial()`](https://kkholst.github.io/lava/reference/multinomial.md)
  : Estimate probabilities in contingency table
- [`normcdf()`](https://kkholst.github.io/lava/reference/normcdf.md)
  [`normpdf()`](https://kkholst.github.io/lava/reference/normcdf.md)
  [`norminv()`](https://kkholst.github.io/lava/reference/normcdf.md) :
  Normal distribution
- [`pairwise_diff()`](https://kkholst.github.io/lava/reference/pairwise_diff.md)
  : Pairwise parameter differences
- [`plot(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/plot.estimate.md)
  : Plot method for 'estimate' objects
- [`stack(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/stack.estimate.md)
  : Stack estimating equations
- [`subset(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/estimate-subset.md)
  [`rev(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/estimate-subset.md)
  [`tail(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/estimate-subset.md)
  [`head(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/estimate-subset.md)
  [`sort(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/estimate-subset.md)
  [`` `[`( ``*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/estimate-subset.md)
  [`with(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/estimate-subset.md)
  : Subset parameter of estimate object
- [`summary(`*`<estimate>`*`)`](https://kkholst.github.io/lava/reference/summary.estimate.md)
  : Summary of estimate objects
- [`var_ic()`](https://kkholst.github.io/lava/reference/var_ic.md) :
  Variance based on influence function

## Simulation functions

- [`plot(`*`<sim>`*`)`](https://kkholst.github.io/lava/reference/plot.sim.md)
  : Plot method for simulation 'sim' objects
- [`sim(`*`<default>`*`)`](https://kkholst.github.io/lava/reference/sim.default.md)
  : Monte Carlo simulation
- [`sim(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/sim.lvm.md)
  : Simulate model
- [`summary(`*`<sim>`*`)`](https://kkholst.github.io/lava/reference/summary.sim.md)
  : Summary method for 'sim' objects
- [`binomial.rd()`](https://kkholst.github.io/lava/reference/binomial.rd.md)
  : Define constant risk difference or relative risk association for
  binary exposure

## Statistical Inference and model tools

- [`backdoor()`](https://kkholst.github.io/lava/reference/backdoor.md) :
  Backdoor criterion
- [`bootstrap()`](https://kkholst.github.io/lava/reference/bootstrap.md)
  : Generic bootstrap method
- [`closed_testing()`](https://kkholst.github.io/lava/reference/closed_testing.md)
  : Closed testing procedure
- [`confpred()`](https://kkholst.github.io/lava/reference/confpred.md) :
  Conformal prediction
- [`diagtest()`](https://kkholst.github.io/lava/reference/diagtest.md) :
  Calculate diagnostic tests for 2x2 table
- [`dsep(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/dsep.lvm.md)
  : Check d-separation criterion
- [`equivalence()`](https://kkholst.github.io/lava/reference/equivalence.md)
  : Identify candidates of equivalent models
- [`gof()`](https://kkholst.github.io/lava/reference/gof.md)
  [`moments()`](https://kkholst.github.io/lava/reference/gof.md)
  [`logLik(`*`<lvmfit>`*`)`](https://kkholst.github.io/lava/reference/gof.md)
  [`score(`*`<lvmfit>`*`)`](https://kkholst.github.io/lava/reference/gof.md)
  [`information(`*`<lvmfit>`*`)`](https://kkholst.github.io/lava/reference/gof.md)
  : Extract model summaries and GOF statistics for model object
- [`information()`](https://kkholst.github.io/lava/reference/information.md)
  : Extract information matrix
- [`mixture()`](https://kkholst.github.io/lava/reference/mixture.md) :
  Estimate mixture latent variable model.
- [`mvnmix()`](https://kkholst.github.io/lava/reference/mvnmix.md) :
  Estimate mixture latent variable model
- [`ordreg()`](https://kkholst.github.io/lava/reference/ordreg.md) :
  Univariate cumulative link regression models
- [`contr()`](https://kkholst.github.io/lava/reference/contr.md) :
  Create contrast matrix
- [`partialcor()`](https://kkholst.github.io/lava/reference/partialcor.md)
  : Calculate partial correlations
- [`pcor()`](https://kkholst.github.io/lava/reference/pcor.md) :
  Polychoric correlation
- [`plot(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/plot.lvm.md)
  : Plot path diagram
- [`predict(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/predict.lvm.md)
  : Prediction in structural equation models
- [`predict(`*`<estimate.mmrm>`*`)`](https://kkholst.github.io/lava/reference/predict.estimate.mmrm.md)
  : Predictions at a single visit from mmrm models
- [`predict_glm()`](https://kkholst.github.io/lava/reference/predict_glm.md)
  : Predict from a GLM with modified coefficients
- [`predictlvm()`](https://kkholst.github.io/lava/reference/predictlvm.md)
  : Predict function for latent variable models
- [`scheffe()`](https://kkholst.github.io/lava/reference/scheffe.md) :
  Calculate simultaneous confidence limits by Scheffe's method
- [`score()`](https://kkholst.github.io/lava/reference/score.md) :
  Extract score function
- [`wkm()`](https://kkholst.github.io/lava/reference/wkm.md) : Weighted
  K-means
- [`zibreg()`](https://kkholst.github.io/lava/reference/zibreg.md) :
  Regression model for binomial data with unkown group of immortals

## Data sets

- [`bmd`](https://kkholst.github.io/lava/reference/bmd.md) :
  Longitudinal Bone Mineral Density Data (Wide format)
- [`bmidata`](https://kkholst.github.io/lava/reference/bmidata.md) :
  Data
- [`brisa`](https://kkholst.github.io/lava/reference/brisa.md) :
  Simulated data
- [`calcium`](https://kkholst.github.io/lava/reference/calcium.md) :
  Longitudinal Bone Mineral Density Data
- [`deprdiag`](https://kkholst.github.io/lava/reference/deprdiag.md) :
  50 patients from Monash Medical Centre, Melbourne
- [`hubble`](https://kkholst.github.io/lava/reference/hubble.md) :
  Hubble data
- [`hubble2`](https://kkholst.github.io/lava/reference/hubble2.md) :
  Hubble data
- [`indoorenv`](https://kkholst.github.io/lava/reference/indoorenv.md) :
  Data
- [`missingdata`](https://kkholst.github.io/lava/reference/missingdata.md)
  : Missing data example
- [`nldata`](https://kkholst.github.io/lava/reference/nldata.md) :
  Example data (nonlinear model)
- [`nsem`](https://kkholst.github.io/lava/reference/nsem.md) : Example
  SEM data (nonlinear)
- [`semdata`](https://kkholst.github.io/lava/reference/semdata.md) :
  Example SEM data
- [`serotonin`](https://kkholst.github.io/lava/reference/serotonin.md) :
  Serotonin data
- [`twindata`](https://kkholst.github.io/lava/reference/twindata.md) :
  Twin menarche data

## Graphics functions

- [`Col()`](https://kkholst.github.io/lava/reference/Col.md) : Generate
  a transparent RGB color
- [`colorbar()`](https://kkholst.github.io/lava/reference/colorbar.md) :
  Add color-bar to plot
- [`click(`*`<default>`*`)`](https://kkholst.github.io/lava/reference/click.md)
  [`idplot()`](https://kkholst.github.io/lava/reference/click.md) :
  Identify points on plot
- [`confband()`](https://kkholst.github.io/lava/reference/confband.md) :
  Add Confidence limits bar to plot
- [`curly()`](https://kkholst.github.io/lava/reference/curly.md) : Adds
  curly brackets to plot
- [`devcoords()`](https://kkholst.github.io/lava/reference/devcoords.md)
  : Returns device-coordinates and plot-region
- [`fplot()`](https://kkholst.github.io/lava/reference/fplot.md) : fplot
- [`images()`](https://kkholst.github.io/lava/reference/images.md) :
  Organize several image calls (for visualizing categorical data)
- [`ksmooth2()`](https://kkholst.github.io/lava/reference/ksmooth2.md) :
  Plot/estimate surface
- [`plotConf()`](https://kkholst.github.io/lava/reference/plotConf.md) :
  Plot regression lines
- [`spaghetti()`](https://kkholst.github.io/lava/reference/spaghetti.md)
  : Spaghetti plot
- [`tikz_lvm()`](https://kkholst.github.io/lava/reference/tikz_lvm.md) :
  TikZ diagram of a lava model

## Matrix functions and linear algebra utilities

- [`Inverse()`](https://kkholst.github.io/lava/reference/Inverse.md) :
  Generalized matrix inverse
- [`blockdiag()`](https://kkholst.github.io/lava/reference/blockdiag.md)
  : Combine matrices to block diagonal structure
- [`revdiag()`](https://kkholst.github.io/lava/reference/revdiag.md)
  [`offdiag()`](https://kkholst.github.io/lava/reference/revdiag.md)
  [`` `revdiag<-`() ``](https://kkholst.github.io/lava/reference/revdiag.md)
  [`` `offdiag<-`() ``](https://kkholst.github.io/lava/reference/revdiag.md)
  : Create/extract 'reverse'-diagonal matrix or off-diagonal elements
- [`rotate2()`](https://kkholst.github.io/lava/reference/rotate2.md) :
  Performs a rotation in the plane
- [`tr()`](https://kkholst.github.io/lava/reference/tr.md) : Trace
  operator
- [`vec()`](https://kkholst.github.io/lava/reference/vec.md) : vec
  operator
- [`vec2sigma()`](https://kkholst.github.io/lava/reference/vec2sigma.md)
  [`sigma2vec()`](https://kkholst.github.io/lava/reference/vec2sigma.md)
  : Covariance matrix from upper-triangular elements

## Utility functions

- [`By()`](https://kkholst.github.io/lava/reference/By.md) : Apply a
  Function to a Data Frame Split by Factors

- [`Combine()`](https://kkholst.github.io/lava/reference/Combine.md) :
  Report estimates across different models

- [`Expand()`](https://kkholst.github.io/lava/reference/Expand.md) :
  Create a Data Frame from All Combinations of Factors

- [`Grep()`](https://kkholst.github.io/lava/reference/Grep.md) : Finds
  elements in vector or column-names in data.frame/matrix

- [`NA2x()`](https://kkholst.github.io/lava/reference/NA2x.md) : Convert
  to/from NA

- [`NR()`](https://kkholst.github.io/lava/reference/NR.md) :
  Newton-Raphson method

- [`PD()`](https://kkholst.github.io/lava/reference/PD.md) : Dose
  response calculation for binomial regression models

- [`Print()`](https://kkholst.github.io/lava/reference/Print.md) :
  Generic print method

- [`click(`*`<default>`*`)`](https://kkholst.github.io/lava/reference/click.md)
  [`idplot()`](https://kkholst.github.io/lava/reference/click.md) :
  Identify points on plot

- [`commutation()`](https://kkholst.github.io/lava/reference/commutation.md)
  : Finds the unique commutation matrix

- [`complete_visits()`](https://kkholst.github.io/lava/reference/complete_visits.md)
  : Expand long-format data

- [`csplit()`](https://kkholst.github.io/lava/reference/csplit.md) :
  Split data into folds

- [`getSAS()`](https://kkholst.github.io/lava/reference/getSAS.md) :
  Read SAS output

- [`lava.options()`](https://kkholst.github.io/lava/reference/lava.options.md)
  :

  Set global options for `lava`

- [`na.pass0()`](https://kkholst.github.io/lava/reference/na.pass0.md) :
  Handle Missing Values in Objects

- [`pdfconvert()`](https://kkholst.github.io/lava/reference/pdfconvert.md)
  : Convert pdf to raster format

- [`rbind(`*`<Surv>`*`)`](https://kkholst.github.io/lava/reference/rbind.Surv.md)
  :

  Appending `Surv` objects

- [`toformula()`](https://kkholst.github.io/lava/reference/toformula.md)
  : Converts strings to formula

- [`trim()`](https://kkholst.github.io/lava/reference/trim.md) : Trim
  string of (leading/trailing/all) white spaces

- [`wait()`](https://kkholst.github.io/lava/reference/wait.md) : Wait
  for user input (keyboard or mouse)

- [`wrapvec()`](https://kkholst.github.io/lava/reference/wrapvec.md) :
  Wrap vector

- [`` `%++%` ``](https://kkholst.github.io/lava/reference/op_concat.md)
  : Concatenation operator

- [`` `%ni%` ``](https://kkholst.github.io/lava/reference/op_match.md) :

  Matching operator (x not in y) oposed to the `%in%`-operator (x in y)

## Latent variable model building

- [`Graph()`](https://kkholst.github.io/lava/reference/Graph.md)
  [`` `Graph<-`() ``](https://kkholst.github.io/lava/reference/Graph.md)
  : Extract graph
- [`Missing()`](https://kkholst.github.io/lava/reference/Missing.md) :
  Missing value generator
- [`Model()`](https://kkholst.github.io/lava/reference/Model.md)
  [`` `Model<-`() ``](https://kkholst.github.io/lava/reference/Model.md)
  : Extract model
- [`Range.lvm()`](https://kkholst.github.io/lava/reference/Range.lvm.md)
  : Define range constraints of parameters
- [`addvar()`](https://kkholst.github.io/lava/reference/addvar.md) : Add
  variable to (model) object
- [`children()`](https://kkholst.github.io/lava/reference/children.md) :
  Extract children or parent elements of object
- [`baptize()`](https://kkholst.github.io/lava/reference/baptize.md) :
  Label elements of object
- [`binomial.rd()`](https://kkholst.github.io/lava/reference/binomial.rd.md)
  : Define constant risk difference or relative risk association for
  binary exposure
- [`cancel()`](https://kkholst.github.io/lava/reference/cancel.md) :
  Generic cancel method
- [`sim(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/sim.lvm.md)
  : Simulate model
- [`` `constrain<-`( ``*`<default>`*`)`](https://kkholst.github.io/lava/reference/constrain-set.md)
  [`` `constrain<-`( ``*`<multigroup>`*`)`](https://kkholst.github.io/lava/reference/constrain-set.md)
  [`constraints()`](https://kkholst.github.io/lava/reference/constrain-set.md)
  : Add non-linear constraints to latent variable model
- [`` `covariance<-`( ``*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/covariance.md)
  : Add covariance structure to Latent Variable Model
- [`startvalues`](https://kkholst.github.io/lava/reference/internal.md)
  [`startvalues0`](https://kkholst.github.io/lava/reference/internal.md)
  [`startvalues1`](https://kkholst.github.io/lava/reference/internal.md)
  [`startvalues2`](https://kkholst.github.io/lava/reference/internal.md)
  [`starter.multigroup`](https://kkholst.github.io/lava/reference/internal.md)
  [`modelPar`](https://kkholst.github.io/lava/reference/internal.md)
  [`modelVar`](https://kkholst.github.io/lava/reference/internal.md)
  [`matrices`](https://kkholst.github.io/lava/reference/internal.md)
  [`pars`](https://kkholst.github.io/lava/reference/internal.md)
  [`pars.lvm`](https://kkholst.github.io/lava/reference/internal.md)
  [`regfix`](https://kkholst.github.io/lava/reference/internal.md)
  [`pars.lvmfit`](https://kkholst.github.io/lava/reference/internal.md)
  [`pars.glm`](https://kkholst.github.io/lava/reference/internal.md)
  [`score.glm`](https://kkholst.github.io/lava/reference/internal.md)
  [`procdata.lvmfit`](https://kkholst.github.io/lava/reference/internal.md)
  [`mat.lvm`](https://kkholst.github.io/lava/reference/internal.md)
  [`reorderdata`](https://kkholst.github.io/lava/reference/internal.md)
  [`graph2lvm`](https://kkholst.github.io/lava/reference/internal.md)
  [`igraph.lvm`](https://kkholst.github.io/lava/reference/internal.md)
  [`subgraph`](https://kkholst.github.io/lava/reference/internal.md)
  [`finalize`](https://kkholst.github.io/lava/reference/internal.md)
  [`randomslope`](https://kkholst.github.io/lava/reference/internal.md)
  [`randomslope<-`](https://kkholst.github.io/lava/reference/internal.md)
  [`lisrel`](https://kkholst.github.io/lava/reference/internal.md)
  [`variances`](https://kkholst.github.io/lava/reference/internal.md)
  [`offdiags`](https://kkholst.github.io/lava/reference/internal.md)
  [`describecoef`](https://kkholst.github.io/lava/reference/internal.md)
  [`parlabels`](https://kkholst.github.io/lava/reference/internal.md)
  [`rsq`](https://kkholst.github.io/lava/reference/internal.md)
  [`stdcoef`](https://kkholst.github.io/lava/reference/internal.md)
  [`CoefMat`](https://kkholst.github.io/lava/reference/internal.md)
  [`CoefMat.multigroupfit`](https://kkholst.github.io/lava/reference/internal.md)
  [`deriv`](https://kkholst.github.io/lava/reference/internal.md)
  [`updatelvm`](https://kkholst.github.io/lava/reference/internal.md)
  [`checkmultigroup`](https://kkholst.github.io/lava/reference/internal.md)
  [`profci`](https://kkholst.github.io/lava/reference/internal.md)
  [`estimate.MAR`](https://kkholst.github.io/lava/reference/internal.md)
  [`missingModel`](https://kkholst.github.io/lava/reference/internal.md)
  [`Identical`](https://kkholst.github.io/lava/reference/internal.md)
  [`gaussian_logLik.lvm`](https://kkholst.github.io/lava/reference/internal.md)
  [`addhook`](https://kkholst.github.io/lava/reference/internal.md)
  [`gethook`](https://kkholst.github.io/lava/reference/internal.md)
  [`multigroup`](https://kkholst.github.io/lava/reference/internal.md)
  [`Weights`](https://kkholst.github.io/lava/reference/internal.md)
  [`fixsome`](https://kkholst.github.io/lava/reference/internal.md)
  [`IV`](https://kkholst.github.io/lava/reference/internal.md)
  [`parameter`](https://kkholst.github.io/lava/reference/internal.md)
  [`Specials`](https://kkholst.github.io/lava/reference/internal.md)
  [`procformula`](https://kkholst.github.io/lava/reference/internal.md)
  [`getoutcome`](https://kkholst.github.io/lava/reference/internal.md)
  [`decomp.specials`](https://kkholst.github.io/lava/reference/internal.md)
  [`rmvn0`](https://kkholst.github.io/lava/reference/internal.md)
  [`dmvn0`](https://kkholst.github.io/lava/reference/internal.md)
  [`logit`](https://kkholst.github.io/lava/reference/internal.md)
  [`expit`](https://kkholst.github.io/lava/reference/internal.md)
  [`tigol`](https://kkholst.github.io/lava/reference/internal.md) : For
  internal use
- [`` `labels<-`( ``*`<default>`*`)`](https://kkholst.github.io/lava/reference/labels-set.md)
  [`` `edgelabels<-`( ``*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/labels-set.md)
  [`edgelabels(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/labels-set.md)
  [`` `nodecolor<-`( ``*`<default>`*`)`](https://kkholst.github.io/lava/reference/labels-set.md)
  [`nodecolor(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/labels-set.md)
  : Define labels of graph
- [`vars()`](https://kkholst.github.io/lava/reference/vars.md)
  [`endogenous()`](https://kkholst.github.io/lava/reference/vars.md)
  [`exogenous()`](https://kkholst.github.io/lava/reference/vars.md)
  [`manifest()`](https://kkholst.github.io/lava/reference/vars.md)
  [`latent()`](https://kkholst.github.io/lava/reference/vars.md)
  [`` `exogenous<-`( ``*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/vars.md)
  [`` `latent<-`( ``*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/vars.md)
  : Extract variable names from latent variable model
- [`eventTime()`](https://kkholst.github.io/lava/reference/eventTime.md)
  : Add an observed event time outcome to a latent variable model.
- [`` `intercept<-`( ``*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/intercept.md)
  : Fix mean parameters in 'lvm'-object
- [`intervention(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/intervention.lvm.md)
  : Define intervention
- [`` `rmvar<-`() ``](https://kkholst.github.io/lava/reference/rmvar.md)
  : Remove variables from (model) object.
- [`lvm()`](https://kkholst.github.io/lava/reference/lvm.md) :
  Initialize new latent variable model
- [`makemissing()`](https://kkholst.github.io/lava/reference/makemissing.md)
  : Create random missing data
- [`mat2lvm()`](https://kkholst.github.io/lava/reference/mat2lvm.md) :
  Create a lava model from an adjacency matrix
- [`subset(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/subset.lvm.md)
  : Extract subset of latent variable model
- [`` `ordinal<-`() ``](https://kkholst.github.io/lava/reference/ordinal-set.md)
  : Define variables as ordinal
- [`parpos()`](https://kkholst.github.io/lava/reference/parpos.md) :
  Generic method for finding indeces of model parameters
- [`path(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/path.md)
  [`effects(`*`<lvmfit>`*`)`](https://kkholst.github.io/lava/reference/path.md)
  : Extract pathways in model graph
- [`regression(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/regression-set.md)
  [`` `regression<-`( ``*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/regression-set.md)
  : Add regression association to latent variable model
- [`index(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/index-lvm.md)
  [`` `index<-`( ``*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/index-lvm.md)
  : Extract the parameter indicies of a lvm object
- [`index()`](https://kkholst.github.io/lava/reference/index-method.md)
  [`` `index<-`() ``](https://kkholst.github.io/lava/reference/index-method.md)
  : Generic method for extract index of an object
- [`timedep()`](https://kkholst.github.io/lava/reference/timedep.md) :
  Time-dependent parameters

## Latent variable model estimation

- [`bootstrap(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/bootstrap.lvm.md)
  [`bootstrap(`*`<lvmfit>`*`)`](https://kkholst.github.io/lava/reference/bootstrap.lvm.md)
  : Calculate bootstrap estimates of a lvm object
- [`compare()`](https://kkholst.github.io/lava/reference/compare.md) :
  Statistical tests
- [`complik()`](https://kkholst.github.io/lava/reference/complik.md) :
  Composite Likelihood for probit latent variable models
- [`confint(`*`<lvmfit>`*`)`](https://kkholst.github.io/lava/reference/confint.lvmfit.md)
  : Calculate confidence limits for parameters
- [`correlation()`](https://kkholst.github.io/lava/reference/correlation.md)
  : Generic method for extracting correlation coefficients of model
  object
- [`estimate(`*`<formula>`*`)`](https://kkholst.github.io/lava/reference/estimate.formula.md)
  : Estimate method for formulas
- [`estimate(`*`<lvm>`*`)`](https://kkholst.github.io/lava/reference/estimate.lvm.md)
  : Estimation of parameters in a Latent Variable Model (lvm)
- [`measurement_error()`](https://kkholst.github.io/lava/reference/measurement_error.md)
  : Two-stage (non-linear) measurement error
- [`modelsearch()`](https://kkholst.github.io/lava/reference/modelsearch.md)
  : Model searching
- [`twostage()`](https://kkholst.github.io/lava/reference/twostage.md) :
  Two-stage estimator
- [`twostage(`*`<lvmfit>`*`)`](https://kkholst.github.io/lava/reference/twostage.lvmfit.md)
  : Two-stage estimator (non-linear SEM)
- [`twostageCV()`](https://kkholst.github.io/lava/reference/twostageCV.md)
  : Cross-validated two-stage estimator
