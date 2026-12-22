/* Hybrid estimators in Section 4. Regression comparisons follow the archived four-setting supplement, Section S3.2. The formulas use the same MathML and glossary
   as the population influence functions on this page. */
(function () {
  'use strict';

  const {id, roman, num, op, sub, sup, frac, wrap, braces, display, math, mark,
    eq, minus, plus, one, diff, complement} = window.EifMath;
  const notation = {...window.EifNotation};
  const i = id('i'), comma = op(','), zero = num(0);
  const hat = a => '<mover accent="true">' + a + '<mo>^</mo></mover>';
  const bar = a => '<mover accent="true">' + a + '<mo>¯</mo></mover>';
  const sq = a => sup(a, num(2));
  const transpose = a => sup(a, op('⊤'));
  const at = (f, a) => f + wrap(a);
  const indexed = (name, index) => sub(id(name), index);
  const bracesSq = a => sq(braces(a));
  const P = text => '<p>' + text + '</p>';
  const details = (label, body) => '<details><summary>' + label + '</summary>' + body + '</details>';
  const sum = (upper, index = i) => '<munderover><mo>∑</mo><mrow>' + index + eq + one +
    '</mrow><mrow>' + upper + '</mrow></munderover>';
  const sumIn = condition => '<munder><mo>∑</mo><mrow>' + i + op(':') + condition + '</mrow></munder>';
  const sumSet = set => '<munder><mo>∑</mo><mrow>' + i + op('∈') + set + '</mrow></munder>';

  function symbol(key, expression, label, definition, role) {
    notation[key] = {label, definition, role};
    return mark(key, expression, notation);
  }
  const trialSet = symbol('trialIndexSet', '<mi mathvariant="normal">ℛ</mi>', 'Trial index set ℛ',
    'The indices i of trial participants, Rᵢ = 1, in the current analysis.',
    'Its size is n_R in an HCT and n₁ in an ECT.');
  const externalSet = symbol('externalIndexSet', '<mi mathvariant="normal">ℰ</mi>', 'External index set ℰ',
    'The indices i of external controls, Rᵢ = 0, in the current analysis.',
    'Together with ℛ it partitions the records included in the analysis.');
  const allRecords = trialSet + op('∪') + externalSet;
  const X = mark('covariates', indexed('X', i));
  const O = mark('record', indexed('O', i));
  const R = mark('source', indexed('R', i));
  const A = mark('treatment', indexed('A', i));
  const Y = mark('outcome', indexed('Y', i));
  const e = mark('randomization', at(id('e'), X));
  const g10 = one + comma + zero;
  const G = (key, index) => mark(key, indexed('I', index + comma + i));
  const I1 = G('indicator1', one), I10 = G('indicator10', g10), I0 = G('indicator0', zero);
  const N = symbol('fitN', indexed('n', roman('HCT')), 'HCT sample size n_HCT',
    'The total number of treated trial participants, randomized controls, and external controls.',
    'All three observed groups enter the hybrid sum.');
  const nR = symbol('fitNR', indexed('n', id('R')), 'Trial sample size n_R',
    'The total number in the two randomized arms.', 'This count normalizes the hybrid sum. It is also the sample size of the trial-only regression.');
  const nE = symbol('fitNE', indexed('n', roman('ECT')), 'ECT sample size n_ECT',
    'The number of treated trial records plus the external controls in this analysis.', 'Both groups enter the ECT sum.');
  const n1 = symbol('fitN1', indexed('n', one), 'Trial treatment group size n₁',
    'The number of treated trial participants retained in this analysis.', 'In the ECT they define the population used for standardization.');
  const n10 = symbol('fitN10', indexed('n', g10), 'Internal control sample size n₁,₀',
    'The number of randomized trial controls.', 'Each control outcome enters the unadjusted trial contrast with weight −1/n₁,₀.');

  function fittedAt(key, name, index, argument, label, definition, role) {
    const f = index ? sub(hat(id(name)), index) : hat(id(name));
    return symbol(key, at(f, argument), label, definition, role);
  }
  const groupNames = ['treated trial participants', 'internal controls', 'external controls'];
  const groupIndices = [one, g10, zero];
  const groupLabels = ['₁', '₁,₀', '₀'];
  const m = groupIndices.map((g, j) => fittedAt('fittedMean' + j, 'm', g, X,
    'Fitted mean m̂' + groupLabels[j] + '(Xᵢ)', 'The predicted outcome for ' + groupNames[j] + ' at participant i’s baseline covariates.',
    'For cross-fitting the prediction comes from the training folds that exclude participant i.'));
  const residual = groupIndices.map((g, j) => fittedAt('fittedResidual' + j, 'ε', g, O,
    'Fitted residual ε̂' + groupLabels[j] + '(Oᵢ)', 'The observed outcome minus its prediction from the outcome model for ' + groupNames[j] + '.',
    'The corresponding group indicator selects the records that supply this residual.'));
  const v = (j) => fittedAt('fittedVariance' + j, 'v', groupIndices[j], X,
    'Fitted variance v̂' + groupLabels[j] + '(Xᵢ)', 'The predicted conditional outcome variance for ' + groupNames[j] + ' at these covariates.',
    'It determines the precision share and scales the raw squared residual in the share correction.');
  const v10 = v(1), v0 = v(2);
  const p = fittedAt('fittedSource', 'p', '', X, 'Fitted trial probability p̂(Xᵢ)',
    'The estimated probability of trial membership at Xᵢ under the three-group hybrid design.',
    'It determines the source odds and the relative availability of internal and external controls.');
  const oddsH = fittedAt('fittedOddsH', 'q', '', X, 'Fitted hybrid participation odds q̂(Xᵢ)',
    'The fitted hybrid probability p̂(Xᵢ) divided by 1 − p̂(Xᵢ) on shared support.',
    'It reweights an external record toward the distribution of trial covariates.');
  const lambda = symbol('fittedShare', at(sup(hat(id('λ')), op('∗')), X), 'Fitted internal-control share λ̂∗(Xᵢ)',
    'The internal-control weight from the fitted source probability and ratio of the two fitted control variances.',
    'The complementary weight goes to the external control mean. Use a share of one at trial-only profiles.');
  const delta = fittedAt('fittedDrift', 'δ', '', X, 'Fitted control-mean difference δ̂(Xᵢ)',
    'The predicted internal control mean minus the predicted external control mean at the same covariates.',
    'It multiplies the three corrections for fitting the precision share.');
  const t = fittedAt('fittedContrast', 't', sup(id('λ'), op('∗')), X, 'Fitted conditional contrast t̂_{λ∗}(Xᵢ)',
    'The fitted treated mean minus the precision-weighted average of the two fitted control means.',
    'The trial participants supply the covariates at which this contrast is averaged.');
  const mP = fittedAt('fittedPooled', 'm', roman('pool'), X, 'Fitted pooled control mean m̂_pool(Xᵢ)',
    'The predicted outcome from one control regression using both sources on shared support.',
    'Under conditional control-mean transportability it estimates the common control mean.');
  const ratio = symbol('fittedRatio', sub(hat(id('r')), roman('R')), 'Working control variance ratio r̂_R',
    'The mean squared residual about the fitted common mean among internal controls divided by its counterpart among external controls.',
    'The analysis estimates one ratio per training fold. The six-record example supplies the ratio directly.');
  const denominator = fittedAt('fittedDenom', 'd', roman('R'), X, 'Fitted weight denominator d̂_R(Xᵢ)',
    'The sum p̂(Xᵢ){1 − e(Xᵢ)} + {1 − p̂(Xᵢ)}r̂_R.',
    'It scales the two control groups’ residual corrections.');
  const mE = fittedAt('fittedExternalECT', 'm', zero + comma + roman('E'), X,
    'Fitted external control mean m̂₀,E(Xᵢ)', 'The external control outcome predicted at Xᵢ from the ECT analysis cohort.',
    'Predictions at the treated patients’ covariates standardize the comparator to the treated group.');
  const oddsE = fittedAt('fittedOddsECT', 'q', roman('E'), X, 'Fitted ECT participation odds q̂_E(Xᵢ)',
    'The ratio p̂_E(Xᵢ)/{1 − p̂_E(Xᵢ)} under the ECT sampling law.',
    'External control residuals receive these weights. In the CGM example, the fitted ECT probabilities ranged from 0.026 to 0.855, so the bounds [0.01, 0.99] were inactive.');
  const resE = fittedAt('fittedResidualECT', 'ε', zero + comma + roman('E'), O, 'ECT residual ε̂₀,E(Oᵢ)',
    'The observed outcome Yᵢ minus m̂₀,E(Xᵢ), evaluated for either source.',
    'The treated records supply the standardized contrast and the external records correct its comparator.');

  function pointEstimate(key, label, name, definition) {
    return symbol('estimate' + key, sub(hat(id('θ')), roman(label)), name, definition,
      'The estimate is in outcome units.');
  }
  const thetaU = pointEstimate('U','HCT-U','AIPW-U estimate in HCT-U',
    'Estimates the precision-weighted statistical target θ̃_{λ∗}, which can differ from the trial effect θ.');
  const thetaR = pointEstimate('R','HCT-R','AIPW-R estimate in HCT-R',
    'Estimates the trial effect θ under the common control mean and trial identification assumptions.');
  const thetaE = pointEstimate('E','ECT','ECT AIPW estimate',
    'Estimates θ_E, the external comparison standardized to treated trial participants. Under the ECT assumptions, θ_E equals θ.');
  const thetaTrial = pointEstimate('Trial','RCT','RCT AIPW estimate',
    'Estimates the trial effect θ by standardizing the two arm means and adding residual corrections.');
  const thetaAnova = pointEstimate('Anova','ANOVA','ANOVA estimate',
    'The difference in observed means between the randomized treatment and control arms.');
  const thetaAncova = pointEstimate('Ancova','ANCOVA','ANCOVA estimate',
    'The fitted treatment coefficient after adjustment for the prespecified baseline terms.');
  const H = symbol('fittedH', at(sub(id('H'), sub(hat(id('η')), i)), O), 'Fitted hybrid numerator Hη̂ᵢ(Oᵢ)',
    'The sum of the four mean and standardization contributions and the three share-derivative contributions.',
    'Each observation supplies one numerator. The sum is divided by the number of trial participants.');
  const HM = symbol('fittedHM', sub(hat(id('H')), roman('M') + comma + i), 'Mean contribution Ĥ_M,i',
    'Trial standardization plus the three group-specific residual corrections.',
    'This component persists when the entire borrowing share is prespecified.');
  const HL = symbol('fittedHL', sub(hat(id('H')), id('λ') + comma + i), 'Share contribution Ĥ_λ,i',
    'The corrections for fitting the source probability and the two control variances.',
    'These terms enter because the precision share determines the borrowing target.');
  const phi = symbol('fittedInfluence', at(sup(sub(hat(id('φ')), roman('HCT-U')), roman('eff')), O), 'Fitted AIPW-U influence value φ̂_HCT-U^eff(Oᵢ)',
    'The fitted numerator minus the estimated HCT-U contrast times Rᵢ, divided by the observed trial fraction.',
    'Its sample variance divided by n_HCT estimates the estimator variance under iid sampling and the stated convergence conditions.');
  const phiR = symbol('fittedInfluenceR', at(sub(hat(id('φ')), roman('HCT-R') + comma + sub(id('r'), id('R'))), O), 'Fitted AIPW-R influence value φ̂_{HCT-R,r_R}(Oᵢ)',
    'The restricted numerator minus Rᵢ times the AIPW-R estimate, divided by the observed trial fraction. The subscript r_R is the probability limit of the scalar fitted ratio.',
    'Under the common-mean restriction it estimates the efficient influence function only when r_R = r(X) almost surely on shared support.');
  const trialFractionHat = symbol('fittedFraction', sub(hat(id('π')), id('R')), 'Observed trial fraction π̂_R',
    'The number of randomized trial participants divided by the total hybrid sample size.', 'It normalizes the fitted influence values under mixture sampling.');
  const varianceLabel = (key, index, label, definition) => symbol(key, sq(sub(hat(id('s')), roman(index))),
    label, definition, 'Taking the square root gives the estimated standard error.');
  const hybridVariance = (key, estimate, method) => symbol(key, at(sq(hat(roman('SE'))), estimate),
    'Squared standard error of ' + method, 'The sample variance of its fitted influence values divided by n_HCT under independent mixture sampling.',
    'The fitted values sum to zero by the estimating equation, so the sum of their squares needs no centering term.');
  const sU = hybridVariance('fitVarianceIID', thetaU, 'AIPW-U');
  const sR = hybridVariance('fitVarianceR', thetaR, 'AIPW-R');
  const sE = varianceLabel('fitVarianceECT','ECT','ECT plug-in variance',
    'The sample variance of the fitted ECT influence values divided by the ECT sample size.');
  const sRCT = varianceLabel('fitVarianceRCT','HC2','HC2 variance for the treatment coefficient',
    'A heteroskedasticity-consistent variance using squared regression weights and leverage-adjusted residual squares.');

  const ratioCorrection = (j, variance) => braces(diff(frac(sq(residual[j]), variance), one));
  const hybridSum = frac(one, nR) + sumSet(allRecords);
  const treatedTerm = frac(I1, e) + residual[0];
  const internalTerm = frac(I10 + lambda, complement(e)) + residual[1];
  const externalTerm = I0 + oddsH + braces(complement(lambda)) + residual[2];
  const multiplier = delta + lambda + braces(complement(lambda));
  const expandedU = display('AIPW-U expanded over all HCT records', [
    [thetaU, eq + hybridSum + op('[') + R + t + plus + treatedTerm],
    ['', minus + internalTerm + minus + externalTerm],
    ['', plus + multiplier + op('(') + minus + frac(diff(R, p), complement(p))],
    ['', plus + frac(I10, complement(e)) + ratioCorrection(1, v10)],
    ['', minus + I0 + oddsH + ratioCorrection(2, v0) + op(')') + op(']')]
  ]);
  const fitDefinitions = display('Quantities evaluated from the hybrid fits', [
    [t, eq + m[0] + minus + lambda + m[1] + minus + braces(complement(lambda)) + m[2]],
    [delta, eq + diff(m[1], m[2])],
    [oddsH, eq + frac(p, complement(p))],
    [lambda, eq + frac(p + braces(complement(e)),
      p + braces(complement(e)) + plus + braces(complement(p)) + frac(v10, v0))]
  ]);
  const unrestricted = P('AIPW-U estimates the hybrid target ' + math(window.EifMath.target) + '. Fit a mean for each group and a conditional variance for each control source. The denominator counts trial participants. The six-record example uses supplied predictions to show how each record enters the sum.') +
    display('AIPW-U in HCT-U', [
      [thetaU, eq + hybridSum + H], [H, eq + HM + plus + HL]
    ]) +
    details('Expand the participant sum', expandedU + P('The first four terms use the fitted contrast and the three outcome residuals. The remaining three correct for fitting the source probability and each control variance. The variance corrections use raw squared residuals.') + fitDefinitions) +
    details('Uncertainty and support', display('AIPW-U under independent mixture sampling', [
      [phi, eq + frac(diff(H, R + thetaU), trialFractionHat)],
      [trialFractionHat, eq + frac(nR, N)],
      [sU, eq + frac(one, N + wrap(diff(N, one))) + sum(N) + bracesSq(phi)]
    ]) + P('With cross-fitting, the fitted quantities for participant i come from folds that exclude that participant. This variance formula assumes independent mixture sampling and requires score convergence and negligible first-order bias from nuisance fitting. The fitted influence values sum to zero. Under the conditions of Theorem 3 and Section 4.6 of the review, the 95% interval for the hybrid target uses the AIPW-U estimate plus or minus 1.96 times this standard error.') +
    P('On shared support, fitted trial probabilities must lie strictly between zero and one and both fitted control variances must be finite and positive. At prespecified trial-only profiles, set the internal control share to one, use only trial terms, and set the share correction to zero. External-only profiles contribute zero. In the CGM application, equation (35) pools 715 held-out influence contributions across five folds for each hybrid AIPW analysis.'));

  const pooledCorrection = frac(p + braces(I10 + plus + I0 + ratio), denominator) + braces(diff(Y, mP));
  const HR = symbol('fittedHR', indexed('H', roman('R') + comma + i), 'Restricted numerator H_R,i',
    'The terms inside the square brackets, evaluated at participant i.',
    'It combines trial standardization with a treated residual and a pooled control residual.');
  const transportable = P('Under HCT-R, both control sources inform the trial effect ' + math(window.EifMath.theta) + '. Fit a common control mean on shared support. In each training sample, divide the internal control mean squared residual by the external control mean squared residual to obtain ' + math(ratio) + '. Write H<sub>R,i</sub> for the fitted contribution.') +
    display('AIPW-R in HCT-R', [[thetaR, eq + hybridSum + HR]]) +
    details('Expand the participant sum', display('AIPW-R in HCT-R', [
      [thetaR, eq + hybridSum + op('[') + R + braces(diff(m[0], mP)) + plus + treatedTerm],
      ['', minus + pooledCorrection + op(']')],
      [denominator, eq + p + braces(complement(e)) + plus + braces(complement(p)) + ratio]
    ]) + P('Both control groups use the same fitted mean. Their residual weights depend on trial participation, randomization and the working ratio for the fold. The six-record example fixes the ratio at 1/1.5.')) +
    details('Uncertainty under independent mixture sampling', display('AIPW-R under independent mixture sampling', [
      [phiR, eq + frac(diff(HR, R + thetaR), trialFractionHat)],
      [trialFractionHat, eq + frac(nR, N)],
      [sR, eq + frac(one, N + wrap(diff(N, one))) + sum(N) + bracesSq(phiR)]
    ]) + P('Under the conditions in Sections 4.4 and 4.6 of the review, the 95% interval for the trial effect uses the AIPW-R estimate plus or minus 1.96 times this standard error. The fitted influence values sum to zero. The subscript r_R denotes the probability limit of the scalar working ratio. We omit the efficiency superscript because the influence function equals the HCT-R EIF only when r_R = r(X) almost surely on shared support.')) +
    details('Interpretation and support', P('Under equal conditional control means, the efficient weights use the conditional variance ratio r(X). One working ratio per fold can preserve the target without attaining the efficiency bound. On shared support, fitted trial probabilities must lie strictly between zero and one and the fitted working ratio must be finite and positive. Prespecified trial-only profiles use the trial control regression. External-only profiles contribute zero.') +
    P('If the conditional means differ, the conventional score with correct source and allocation probabilities targets the contrast induced by the working ratio. For AIPW-R, equation (35) uses the influence contributions evaluated at the fitted working ratio.'));

  const weightE = braces(diff(R, wrap(complement(R)) + oddsE));
  const ect = P('To estimate ' + math(window.EifMath.thetaE) + ', fit the outcome regression among external controls and the participation probability ' + math(window.EifMath.pE) + ' in both ECT groups. The treated mean enters through the observed trial outcomes. Divide by the number of retained trial participants.') +
    display('AIPW in the ECT', [
      [thetaE, eq + frac(one, n1) + sum(nE) + weightE + resE]
    ]) + details('Expand the participant sum', display('ECT treated and external sums', [
      [thetaE, eq + frac(one, n1) + sumSet(trialSet) + braces(diff(Y, mE))],
      ['', minus + frac(one, n1) + sumSet(externalSet) + oddsE + braces(diff(Y, mE))]
    ]) + P('Each treated trial participant contributes the observed outcome minus the predicted external control mean at the same covariates. The weighted external control residuals correct the standardized predictions.')) +
    details('Uncertainty and support', display('ECT plug-in variance', [
      [sE, eq + frac(nE, wrap(diff(nE, one)) + sq(n1)) + sum(nE) + op('[') + R + bracesSq(diff(resE, thetaE))],
      ['', plus + wrap(complement(R)) + sq(oddsE) + sq(resE) + op(']')]
    ]) + P('Under consistency, mean transportability of the control outcome and external support, ' + math(window.EifMath.thetaE + eq + window.EifMath.theta) + '. The variance formula uses independent mixture sampling.') +
    P('The CGM analysis bounds fitted ECT participation probabilities to [0.01, 0.99]. All fitted values fell inside these limits. If clipping changes the limiting odds, the usual protection against outcome-regression misspecification can fail. The plug-in variance requires convergence of the fitted score and a negligible remainder.'));

  const betaA = symbol('fittedBetaA', sub(hat(id('β')), id('A')), 'Treatment coefficient β̂_A',
    'The coefficient of randomized treatment in the fitted trial-only regression.', 'The selected design matrix determines whether baseline covariates adjust the estimate.');
  const b = symbol('trialBasis', at(id('b'), X), 'Baseline adjustment terms b(Xᵢ)',
    'Prespecified baseline covariates or transformations, excluding the treatment indicator and intercept.', 'The ANCOVA regression includes these terms with a common slope.');
  const L = symbol('trialWeights', id('L'), 'Least-squares matrix L',
    'For full-column-rank trial design matrix D, L = (DᵀD)⁻¹Dᵀ.', 'Multiplying L by the outcome vector gives the fitted regression coefficients.');
  const LA = symbol('trialOutcomeWeight', indexed('L', id('A') + i), 'Outcome weight L_Ai',
    'The entry for participant i in the treatment-coefficient row of L.', 'Multiplying each trial outcome by its entry and summing gives the treatment estimate.');
  const leverage = symbol('trialLeverage', indexed('h', i), 'Leverage hᵢ',
    'The ith diagonal entry of DL, the projection matrix of the fitted regression.', 'HC2 divides the squared residual by 1 − hᵢ.');
  const rTrial = symbol('trialResidualFitted', sub(hat(id('r')), i), 'Trial regression residual r̂ᵢ',
    'The observed trial outcome minus the outcome predicted by the fitted regression.', 'Its squared value enters the HC2 variance.');
  const betaB = symbol('trialBaselineSlope', sub(hat(id('β')), id('b')), 'Fitted common slope β̂_b',
    'The coefficients of the prespecified baseline terms in the ANCOVA regression.', 'They translate the arm difference in baseline covariates into the adjustment to the raw contrast.');
  function armMean(name, treated) {
    const group = treated ? 'treated arm' : 'randomized control arm';
    const what = name === 'Y' ? 'observed outcomes' : 'baseline adjustment vectors';
    return symbol('armMean' + name + (treated ? 'T' : 'C'), sub(bar(id(name)), treated ? one : g10),
      'Mean of ' + what + ' in the ' + group, 'The arithmetic mean of the ' + what + ' across records in this trial arm.',
      name === 'Y' ? 'The difference between the two arm means gives the unadjusted estimate.' :
        'The difference between the arms’ mean covariates determines the size of the ANCOVA correction.');
  }
  const differenceY = diff(armMean('Y', true), armMean('Y', false));
  const baselineDifference = diff(armMean('b', true), armMean('b', false));
  const D = symbol('trialDesignMatrix', id('D'), 'Trial regression design matrix D',
    'Each randomized participant supplies a row containing the intercept and treatment assignment. ANCOVA also includes prespecified baseline terms.',
    'The design matrix determines the least-squares weights and each record’s leverage.');
  const fittedAssignment = symbol('fittedTrialAssignment', sub(hat(id('A')), i), 'Fitted treatment indicator Âᵢ',
    'The fitted value from regressing treatment on an intercept and the baseline adjustment terms across the randomized participants.',
    'Subtracting this value from observed treatment gives the residual used to calculate the ANCOVA outcome weight.');
  const tildeA = '<mover accent="true">' + id('A') + '<mo>~</mo></mover>';
  const residualAssignment = symbol('residualTrialAssignment', sub(tildeA, i), 'Residualized treatment',
    'The observed treatment indicator minus its fitted value from the trial regression of treatment on the baseline terms and an intercept.',
    'Its value for participant i supplies the numerator of that participant’s weight. The denominator sums its square over all trial participants.');
  const trialSum = sub(op('∑'), i);
  const sumOverArm = assignment => sumIn(R + eq + one + comma + A + eq + assignment);
  function trialCase(label, terms) {
    // A phone can wrap at a mathematical operator without separating a sum from its outcome.
    return '<div class="trial-case"><h4>' + label + '</h4><div class="trial-case-equation">' +
      terms.map(term => math('<mstyle displaystyle="true">' + term + '</mstyle>')).join('') +
      '</div></div>';
  }
  const trial = P('RCT AIPW estimates the trial effect ' + math(window.EifMath.theta) + '. Average the fitted contrast over trial participants and correct both arm means using the known assignment probabilities.') +
    display('RCT AIPW estimator', [
      [thetaTrial, eq + frac(one, nR) + sumSet(trialSet) + op('[') + diff(m[0], m[1])],
      ['', plus + frac(A, e) + residual[0] + minus + frac(complement(A), complement(e)) + residual[1] + op(']')]
    ]) +
    P('The six-record calculator below illustrates two regression comparisons from Section S3.2 of the archived four-setting supplement. ANOVA and ANCOVA each estimate a treatment coefficient using the four randomized participants.') +
    display('Shared trial regression form', [
      [betaA, eq + sum(nR) + LA + Y],
      [L, eq + sup(wrap(transpose(D) + D), minus + one) + transpose(D)]
    ]) +
    P('The ANOVA design row is ' + math(wrap(one + comma + A)) + '. Common-slope ANCOVA uses ' +
      math(wrap(one + comma + A + comma + transpose(b))) + '. Here ' + math(residualAssignment) +
      ' is the residual from regressing treatment on the baseline terms and an intercept in the trial.') +
    '<div class="trial-case-display" role="group" aria-label="Two forms of the randomized trial estimator">' +
    '<div class="trial-cases-lhs">' + math(betaA + eq) + '</div><div class="trial-cases">' +
    '<svg class="trial-brace" aria-hidden="true" viewBox="0 0 12 100" preserveAspectRatio="none"><path d="M11 0 Q6 0 6 6 V43 Q6 49 1 50 Q6 51 6 57 V94 Q6 100 11 100" vector-effect="non-scaling-stroke"/></svg>' +
    trialCase('ANOVA (unadjusted)', [
      thetaAnova + eq + frac(one, n1) + sumOverArm(one) + Y, minus + frac(one, n10) + sumOverArm(zero) + Y, eq + differenceY
    ]) +
    trialCase('ANCOVA (baseline-adjusted)', [
      thetaAncova + eq + frac(trialSum + residualAssignment + Y, trialSum + sq(residualAssignment)),
      eq + wrap(differenceY), minus + transpose(wrap(baselineDifference)) + betaB
    ]) +
    '</div></div>' + details('HC2 variance for either regression', display('HC2 variance of the treatment coefficient', [
      [sRCT, eq + sum(nR) + sq(LA) + frac(sq(rTrial), complement(leverage))]
    ]) + P('Use the weights, fitted outcome residuals and leverages from the selected regression. The design matrix must have full column rank, with leverage below one for each contributing record. The regression example assumes constant treatment allocation for these coefficient comparisons. With covariate-dependent allocation, recovering the trial effect generally requires trial standardization or appropriate weighting.'));

  const j = id('j');
  function trialWeights(adjustment) {
    if (adjustment === 'anova') {
      return display('ANOVA outcome weight', [[LA, eq + frac(A, n1) + minus + frac(complement(A), n10)]]);
    }
    return display('ANCOVA outcome weights by treatment residualization', [
      [residualAssignment, eq + diff(A, fittedAssignment)],
      [LA, eq + frac(residualAssignment, sum(nR, j) + sq(mark('residualTrialAssignment', sub(tildeA, j), notation)))]
    ]);
  }

  const views = {unrestricted, transportable, ect, rct: trial};
  window.EifNotation = Object.freeze(notation);
  window.EifEstimatorFormulas = Object.freeze({
    render: model => views[model],
    trialWeights
  });
}());
