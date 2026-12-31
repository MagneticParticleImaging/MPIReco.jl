# Writes the forms of the plans in this folder: `julia --project reconstructions/forms.jl`. The plans stay as they are in the
# files. Settings without a help text take the docstring of their parameter.
using MPIReco

sub(plan, entries...; help = nothing) = RecoForm(plan, collect(FormEntry, entries); help)

const MATRIX = SystemMatrixBasedNormalization()
solverplan(T; options...) = RecoPlan(T; normalizeReg = MATRIX, options...)

# The settings of the solvers with their usual texts. `setting(name; label, help, ...)` changes them for one solver.
const ADVANCED = "Advanced solver options"
const SETTINGS = (
  iterations = (label = "Iterations", limits = (1, 10000), group = "Solver"),
  shuffleRows = (label = "Shuffled rows", group = "Solver"),
  rho = (label = "Step size", group = "Solver"),
  restart = (label = "Restart", group = "Solver", choices = ["none" => :none, "gradient" => :gradient]),
  iterationsInner = (label = "Inner iterations", limits = (1, 1000), group = "Solver"),
  iterationsCG = (label = "Inner CG iterations", limits = (1, 1000), group = "Solver"),
  normalizeReg = (label = "Penalty scaling", group = ADVANCED,
                  help = "Scaling of the penalty weights with the mean size of the system matrix or of the measurement. With " *
                         "the matrix, similar weights suit different calibrations.",
                  choices = ["matrix" => MATRIX, "measurement" => MeasurementBasedNormalization(), "none" => NoNormalization()]),
  randomized = (label = "Random rows", group = ADVANCED),
  subMatrixFraction = (label = "Fraction of random rows", limits = (0, 1), group = ADVANCED),
  greedy_randomized = (label = "Greedy random rows", group = ADVANCED),
  seed = (label = "Random seed", group = ADVANCED),
  vary_rho = (label = "Penalty adaptation", group = ADVANCED, choices = ["none" => :none, "balance" => :balance, "PnP" => :PnP]),
  theta = (label = "Acceleration start", group = ADVANCED),
  sigma_fac = (label = "Momentum factor", limits = (0, 1), group = ADVANCED),
  relTol = (label = "Relative tolerance", group = ADVANCED),
  absTol = (label = "Absolute tolerance", group = ADVANCED),
  tolInner = (label = "Inner CG tolerance", group = ADVANCED))
setting(name; prefix = "", texts...) = FormEntry(name, "$prefix$name"; SETTINGS[name]..., texts...)
settings(names...; kwargs...) = [setting(name; kwargs...) for name in names]

const KACZMARZ = (:iterations, :shuffleRows, :normalizeReg, :randomized, :subMatrixFraction, :greedy_randomized, :seed)
function solver(plan)
  plan.reco.solver = solverplan(KaczmarzSpec)
  penalty = setting(:rho; label = "Penalty parameter")
  tolerances = settings(:relTol, :absTol, :tolInner)
  FormEntry(:solver, "reco.solver"; label = "Solver", group = "Solver", choices = [
    "Kaczmarz" => sub(plan.reco.solver, settings(KACZMARZ...)..., setting(:theta; label = "Greedy relaxation");
      help = "Uses one frequency component after the other, needs few iterations. For L2 penalties and one other."),
    "CGNR" => sub(solverplan(CGNRSpec), settings(:iterations, :normalizeReg, :relTol)...;
      help = "Conjugate gradients, also fast on a GPU. Takes only L2 penalties."),
    "FISTA" => sub(solverplan(FISTASpec; restart = :none),
      settings(:iterations, :rho, :restart, :normalizeReg, :theta, :relTol)...;
      help = "Accelerated gradient steps, for one penalty."),
    "OptISTA" => sub(solverplan(OptISTASpec), settings(:iterations, :rho, :normalizeReg, :theta, :relTol)...;
      help = "A variant of FISTA with optimized steps."),
    "POGM" => sub(solverplan(POGMSpec; restart = :none),
      settings(:iterations, :rho, :restart, :normalizeReg, :theta, :sigma_fac, :relTol)...;
      help = "A variant of FISTA that often needs fewer iterations."),
    "ADMM" => sub(solverplan(ADMMSpec; vary_rho = :none), setting(:iterations), penalty,
      settings(:iterationsCG, :normalizeReg, :vary_rho)..., tolerances...;
      help = "Splits the problem, for several penalties."),
    "SplitBregman" => sub(solverplan(SplitBregmanSpec), settings(:iterations, :iterationsInner)..., penalty,
      settings(:iterationsCG, :normalizeReg)..., tolerances...;
      help = "Splits the problem like ADMM, with an additional loop."),
    "PseudoInverse" => sub(solverplan(PseudoInverseSpec), setting(:normalizeReg);
      help = "Solves the problem directly with a decomposition of the whole system matrix. Takes only L2 penalties.")])
end
regularization(path) = [
  FormEntry(:penalties, "$path.regParams.penalties"; label = "Penalties", group = "Regularization"),
  FormEntry(:enforcePositive, "$path.regParams.constraints.enforcePositive"; label = "Positive values", group = "Regularization"),
  FormEntry(:enforceReal, "$path.regParams.constraints.enforceReal"; label = "Real values", group = "Regularization")]
device() = FormEntry(:arrayType; label = "Device", group = "Computation")

calibration(; targets = ["model.sf"], kwargs...) =
  FormEntry(:sf, targets; label = "System matrix", group = "System matrix", kwargs...)
shared(name, paths; group, kwargs...) = FormEntry(name, ["$path.$name" for path in paths]; group, kwargs...)
# The settings of the measurement in the step `pre`. Some have to agree with those of the system matrix in `model`.
measurement(pre, model) = [
  shared(:frames, [pre]; label = "Frames", group = "Measurement"),
  shared(:numAverages, [pre]; label = "Averaged frames", group = "Measurement"),
  shared(:neglectBGFrames, [pre]; label = "Count only object frames", group = "Advanced measurement options"),
  shared(:numPeriodAverages, [pre, "model.freqFilter"]; label = "Averaged periods", group = "Advanced measurement options"),
  shared(:numPeriodGrouping, [pre, "model.freqFilter"]; label = "Grouped periods", group = "Advanced measurement options"),
  shared(:tfCorrection, [pre, model]; label = "Transfer function", group = "Corrections"),
  shared(:spectralLeakageCorrection, [pre]; label = "Spectral leakage", group = "Corrections")]
function background(plan, path, names)
  empty = FormEntry(:emptyMeas; label = "Empty measurement")
  choices = (
    none = sub(plan.measBGCorrection; help = "No correction."),
    internal = sub(RecoPlan(InternalBackgroundCorrectionParameters), FormEntry(:interpolateBG; label = "Interpolation");
                   help = "Subtracts the background frames of the measurement itself."),
    external = sub(RecoPlan(SimpleExternalBackgroundCorrectionParameters), empty, FormEntry(:bgFrames; label = "Background frames");
                   help = "Subtracts a measurement without an object."),
    interpolated = sub(RecoPlan(LinearInterpolatedExternalBackgroundCorrectionParameters), empty,
                       FormEntry(:bgFrames; label = "Background frames"), FormEntry(:bgFramesPost; label = "Background frames after");
                       help = "Interpolates between measurements without an object before and after."))
  FormEntry(:measBGCorrection, "$path.measBGCorrection"; label = "Background", group = "Corrections",
            choices = [string(name) => choices[name] for name in names])
end
frequencies() = [
  FormEntry(:SNRThresh, "model.freqFilter.SNRThresh"; label = "SNR threshold", group = "Frequencies"),
  FormEntry(:minFreq, "model.freqFilter.minFreq"; label = "Lowest frequency", unit = "Hz", group = "Frequencies"),
  FormEntry(:maxFreq, "model.freqFilter.maxFreq"; label = "Highest frequency", unit = "Hz", group = "Frequencies"),
  FormEntry(:recChannels, "model.freqFilter.recChannels"; label = "Receive channels", group = "Frequencies"),
  FormEntry(:maxMixingOrder, "model.freqFilter.maxMixingOrder"; label = "Largest mixing order", group = "Advanced frequency options"),
  FormEntry(:numSidebandFreqs, "model.freqFilter.numSidebandFreqs"; label = "Sideband frequencies", group = "Advanced frequency options")]
matrix(path = "model") = FormEntry(:calibBGCorrection, "$path.calibBGCorrection"; label = "Background of the calibration", group = "System matrix")
asreal() = shared(:loadasreal, ["pre", "model"]; label = "Real numbers", group = "Computation")
grid() = [
  FormEntry(:gridsize, "model.gridding.gridsize"; label = "Image size", unit = "voxels", group = "Image"),
  FormEntry(:fov, "model.gridding.fov"; label = "Field of view", unit = "m", group = "Image"),
  FormEntry(:center, "model.gridding.center"; label = "Center", unit = "m", group = "Image")]
weighting(plan) = FormEntry(:weighting; label = "Weights", group = "Weights", choices = [
  "none" => sub(plan.weighting; help = "All frequency components have the same weight."),
  "calibration" => sub(RecoPlan(SystemMatrixWhiteningWeightingParameters);
    help = "Less weight for components with much noise in the background measurements of the calibration."),
  "whitening" => sub(RecoPlan(WhiteningWeightingParameters), FormEntry(:whiteningMeas; label = "Noise measurement");
    help = "Less weight for components with much noise in a measurement."),
  "rows" => sub(RecoPlan(RowNormWeightingParameters); help = "The inverse norm of the rows of the system matrix."),
  "channels" => sub(RecoPlan(ChannelWeightingParameters), FormEntry(:channelWeights; label = "Channel weights");
    help = "One weight per receive channel.")])

const CORRECTIONS = (:none, :internal, :external, :interpolated)
singlepatch(plan) = [calibration(); matrix(); measurement("pre", "model"); background(plan.pre, "pre", CORRECTIONS); frequencies()]
dense(plan) = [singlepatch(plan); solver(plan); regularization("reco"); grid(); weighting(plan); asreal(); device()]
function sparse(plan)
  compression = [
    FormEntry(:sparseTrafo, "model.sparseTrafo"; label = "Transform", group = "Compression",
              choices = ["FFT" => "FFT", "DCT-II" => "DCT-II", "DCT-IV" => "DCT-IV"]),
    FormEntry(:redFactor, "model.redFactor"; label = "Kept fraction", group = "Compression"),
    FormEntry(:thresh, "model.thresh"; label = "Threshold", group = "Compression"),
    FormEntry(:useDFFoV, "model.useDFFoV"; label = "Drive field region", group = "Compression")]
  [singlepatch(plan); compression; solver(plan); regularization("reco"); weighting(plan); asreal(); device()]
end
function handsfree(plan)
  plan.reco.normalizeReg = MATRIX
  names = [:iterbounds => "Range of iterations", :startλ => "First penalty weight", :SNRbounds => "SNR bounds",
           :stoppingParas => "Stopping parameters", :equalizeIters => "Expected iterations", :flattenIters => "Smooth iterations"]
  entries = [FormEntry(name, "reco.$name"; label, group = "Solver") for (name, label) in names]
  constraints = [FormEntry(:enforcePositive, "reco.enforcePositive"; label = "Positive values", group = "Regularization"),
                 FormEntry(:enforceReal, "reco.enforceReal"; label = "Real values", group = "Regularization")]
  [singlepatch(plan); entries; setting(:normalizeReg; prefix = "reco."); constraints; grid(); weighting(plan); asreal()]
end
function estimation(plan)
  plan.reco.solver = solverplan(KaczmarzSpec)
  patterns = [
    FormEntry(:loader, "bgEstimation.bgDict.loader"; label = "Background sources", group = "Background estimation"),
    FormEntry(:dictSize, "bgEstimation.bgDict.dictSize"; label = "Patterns", group = "Background estimation"),
    FormEntry(:β, "bgEstimation.β"; label = "Background weight", group = "Background estimation")]
  options = settings(KACZMARZ[1:2]..., KACZMARZ[4:end]...; prefix = "reco.solver.")
  scaling = setting(:normalizeReg; prefix = "reco.solver.", choices = ["matrix" => MATRIX, "none" => NoNormalization()],
                    help = "Scaling of the penalty weights with the mean size of the system matrix.")
  [singlepatch(plan); patterns; options; scaling; regularization("reco"); grid(); weighting(plan); asreal(); device()]
end
function twostep(plan)
  plan.high.reco.solver = solverplan(KaczmarzSpec)
  plan.low.reco.solver = solverplan(KaczmarzSpec)
  # The same value in both steps
  both(e) = FormEntry(e.key, ["$step.$target" for step in ("high", "low") for target in e.targets]; e.label, e.help, e.group,
                      e.unit, e.limits, e.choices)
  steps = [FormEntry(Symbol(step, uppercasefirst(string(name))), "$step.reco.$path"; label = "$label, $step", group, limits)
           for (name, path, label, group, limits) in ((:iterations, "solver.iterations", "Iterations", "Solver", (1, 10000)),
                                                      (:penalties, "regParams.penalties", "Penalties", "Regularization", nothing))
           for step in ("high", "low")]
  same = [calibration(); matrix(); measurement("pre", "model"); frequencies(); setting(:normalizeReg; prefix = "reco.solver.");
          regularization("reco")[2:3]; grid(); asreal(); device()]
  [FormEntry(:threshold; label = "Threshold", limits = (0, 1), group = "Steps"); steps; both.(same)]
end
function multipatch(plan)
  patches = FormEntry(:roundPatches, "model.opParams.roundPatches"; label = "Round positions", group = "System matrix")
  loading = measurement("pre.pre", "model.opParams")
  [calibration(); matrix("model.opParams"); patches; loading; background(plan.pre.pre, "pre.pre", (:none, :external));
   frequencies(); solver(plan); regularization("reco"); weighting(plan); device()]
end
function motion(plan)
  plan.pre.windowType = 1
  periodic = [
    FormEntry(:frames, "pre.frames"; label = "Frames", group = "Measurement"),
    FormEntry(:choosePeak, "pre.choosePeak"; label = "Peak", group = "Motion"),
    FormEntry(:higherHarmonic, "pre.higherHarmonic"; label = "Harmonic", group = "Motion"),
    FormEntry(:alpha, "pre.alpha"; label = "Window width", group = "Motion"),
    FormEntry(:windowType, "pre.windowType"; label = "Window", group = "Motion",
              choices = ["Hann" => 1, "FT1A05" => 2, "rectangle" => 3]),
    FormEntry(:samplingPrecision, "pre.samplingPrecision"; label = "Exact samples", group = "Motion")]
  [calibration(; targets = ["model.sf", "pre.sf"]); matrix("model.opParams"); periodic;
   background(plan.pre, "pre", (:none, :external)); frequencies(); solver(plan); regularization("reco"); weighting(plan); device()]
end
function lowlevel(plan)
  model = [FormEntry(name, "model.$name"; label, group = "System matrix")
           for (name, label) in (:S => "Operator", :grid => "Grid", :space => "Space", :op => "Basis")]
  weights = FormEntry(:weights, "weighting.weights"; label = "Weights", group = "Weights")
  [model; solver(plan); regularization("reco"); weights; device()]
end

TEXTS = Dict(
  "SinglePatch" => (dense, "Single patch", "Reconstruction of one field of view with a system matrix."),
  "SinglePatchSparse" => (sparse, "Single patch, compressed", "Reconstruction with a compressed system matrix, which needs less memory."),
  "SinglePatchHandsFree" => (handsfree, "Single patch, hands-free", "Chooses the penalty and the number of iterations from the noise."),
  "SinglePatchBGEstimation" => (estimation, "Single patch with background", "Estimates the image and the background together."),
  "SinglePatchTwoStep" => (twostep, "Single patch in two steps", "Reconstructs high and low concentrations one after the other."),
  "MultiPatch" => (multipatch, "Multi-patch", "Reconstruction of several fields of view as one image."),
  "MultiPatchMotion" => (motion, "Multi-patch with motion", "Reconstructs the states of an object in periodic motion."),
  "LowLevel" => (lowlevel, "Arrays", "Reconstruction of an array with an operator, without files."))
for (name, (entries, label, help)) in TEXTS
  file = joinpath(@__DIR__, "$name.toml")
  plan = loadPlan(file, MPI())
  saveForm(file, RecoForm(plan, entries(plan); label, help), MPI())
end
