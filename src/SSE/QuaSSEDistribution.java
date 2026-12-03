package SSE;

import beast.base.core.Input;
import beast.base.core.Function;
import beast.base.core.ProgramStatus;
import beast.base.inference.State;
import beast.base.inference.parameter.RealParameter;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeUtils;
import beast.base.evolution.alignment.TaxonSet;
import beast.base.inference.parameter.BooleanParameter;
import java.util.Set;

import java.util.Arrays;
import java.util.List;
import java.util.LinkedHashSet;
import java.util.Random;
import java.util.function.IntConsumer;
import beast.base.inference.distribution.ParametricDistribution;
import beast.base.inference.distribution.Uniform;
import beast.base.inference.distribution.LogNormalDistributionModel;
import org.apache.commons.math.MathException;

public class QuaSSEDistribution extends QuaSSEProcess {

    public final Input<String> integrationBackendInput = new Input<>("integrationBackend",
            "Integration implementation: java or native T/X segments (requires fftBackend=fftw).", "java");
    private QuaSSENativeIntegrator nativeLo, nativeHi, nativeELo, nativeEHi;
    public final Input<Boolean> useThreadsInput = new Input<>("useThreads",
            "Use native workers to integrate independent branches whose cached results need updating.", false);
    public final Input<Integer> maxNrOfThreadsInput = new Input<>("threads",
            "Maximum branch workers; a nonpositive value uses the BEAST thread budget.", -1);
    private int branchWorkers;
    private QuaSSEBranchTraversal traversal;
    private Workspace[] workspaces;

    // Each active branch has exclusive use of both native plans and a spectrum for each resolution.
    private static final class Workspace implements AutoCloseable {
        final QuaSSENativeIntegrator lo, hi;
        final double[] spectrumLo, spectrumHi;

        // Allocate both owners together. Native real transforms are prepared on their first use.
        Workspace(int nLo, int nHi, int dims) {
            spectrumLo = new double[2 * nLo];
            spectrumHi = new double[2 * nHi];
            lo = new QuaSSENativeIntegrator(nLo, dims);
            try {
                hi = new QuaSSENativeIntegrator(nHi, dims);
            } catch (RuntimeException | Error failure) {
                lo.close();
                throw failure;
            }
        }

        @Override
        public void close() {
            lo.close();
            hi.close();
        }
    }

    public final Input<RealParameter> fossilSamplingRateInput = new Input<>("fossilSamplingRate",
            "Constant non-removing fossil sampling rate; defaults to zero.");
    public final Input<RealParameter> presentSamplingProbabilityInput = new Input<>("presentSamplingProbability",
            "Probability of sampling a living lineage; defaults to one.");
    private double fossilSamplingRate, presentSamplingProbability = 1;
    public final Input<Boolean> conditionOnRootInput = new Input<>("conditionOnRoot",
            "Start at a sampled bifurcation (default true), rather than a single-lineage origin.", true);
    public final Input<RealParameter> originInput = new Input<>("origin", "Origin age, required only when conditionOnRoot=false.");
    public final Input<Boolean> conditionOnSamplingInput = new Input<>("conditionOnSampling",
            "Condition on sampled descendants of either kind; default true if neither sampling flag is supplied.");
    public final Input<Boolean> conditionOnRhoSamplingInput = new Input<>("conditionOnRhoSampling",
            "Condition on sampled living descendants; mutually exclusive with conditionOnSampling.");
    private boolean conditionOnRoot = true, conditionOnSampling = true, conditionOnRhoSampling;
    private double startingAge;
    // Rebuilt at every endpoint evaluation, including after rejected MCMC proposals.
    private double startTraitLogScale, startTraitLeftMass, startTraitRightMass;
    private boolean hasFossils, hasTerminalFossils, hasBifurcations;
    // One reusable probability workspace per resolution: terminal-fossil E, then living-sample Q.
    private double[][] fossilELo, fossilEHi, scratchELo, scratchEHi, fftBufferELo, fftBufferEHi;
    public final Input<RealParameter> driftInput = new Input<>("drift", "Trait drift for an automatic grid.");
    public final Input<Function> diffusionInput = new Input<>("diffusion", "Diffusion variance rate for an automatic grid.");
    private QuaSSEGrid automaticGrid;

    final public Input<LinkFn> q2mLambdaInput = new Input<>("q2mLambda", "Function converting quantitative trait into lambda parameter.", Input.Validate.REQUIRED);
    final public Input<LinkFn> q2mMuInput = new Input<>("q2mMu", "Function converting quantitative trait into mu parameter.", Input.Validate.REQUIRED);
    final public Input<LinkFn> q2dInput = new Input<>("q2d", "Function converting quantitative trait into initial D values.", Input.Validate.REQUIRED);

    public final Input<TaxonSet> subtreeTaxaInput = new Input<>("subtreeTaxa", "Taxa whose MRCA designates the focal stem and clade.");
    public final Input<LinkFn> subtreeLambdaInput = new Input<>("subtreeLambda", "Optional speciation link on the focal lineage.");
    public final Input<LinkFn> subtreeMuInput = new Input<>("subtreeMu", "Optional extinction link on the focal lineage.");
    public final Input<BooleanParameter> useSubtreeRatesInput = new Input<>("useSubtreeRates",
            "Activate both supplied subtree links; defaults to true with subtreeTaxa.");

    // dimension state
    protected int nDimensions = 2;
    protected int nDimensionsE = 1;
    protected int nDimensionsD = 1;

    // The four arrays for one regime travel together through Java and native integration.
    // Inherited links share the corresponding global arrays. Refresh only between traversals.
    private final class Rates {
        final LinkFn lambda, mu;
        double[] birthLo, birthHi, deathLo, deathHi;

        Rates(LinkFn lambda, LinkFn mu) {
            this.lambda = lambda;
            this.mu = mu;
        }

        // A shared link may already be clean following another consumer's parameter refresh.
        void refresh() {
            if (lambda != null) lambda.refreshParams();
            if (mu != null) mu.refreshParams();
            birthLo = lambda == null ? global.birthLo : evaluate(lambda, xLo, birthLo);
            birthHi = lambda == null ? global.birthHi : evaluate(lambda, xHi, birthHi);
            deathLo = mu == null ? global.deathLo : evaluate(mu, xLo, deathLo);
            deathHi = mu == null ? global.deathHi : evaluate(mu, xHi, deathHi);
        }

        private double[] evaluate(LinkFn link, double[] x, double[] previous) {
            double[] output = previous != null && previous.length == x.length ? previous : new double[x.length];
            return link.getY(x, output, true);
        }
    }

    private Rates global, focal;
    private LinkFn q2d;
    private Set<String> anchors;
    private boolean[] focalBranches;
    private Node focalStem;

    private Rates ratesAt(int node) {
        return focalStem != null && focalBranches[node] ? focal : global;
    }

    // state that matters directly for calculateLogP
    private double[][][] esDsLo, esDsHi; // first dimension are nodes, second is Es and Ds, third is each E (or D) along X ruler
    protected double[][][] fftBufferEsDsLo, fftBufferEsDsHi; // same as above, to be used in propagate in X (during convolution)
    protected double[][][] scratchLo, scratchHi;
    private double[] logNormalizationFactors;

    // A key describes the ordinary branch ending at its parent's age. The child visit results
    // additionally certify that both inputs to this merge still represent the same subtrees.
    private record Branch(int parent, int left, int right, double start, double end,
                          String taxon, Double observation, boolean focal) {}

    // Compare numerical inputs: a shared link can be clean after another consumer refreshes it,
    // and a restored grid can have equal coordinates under a different revision number.
    private final class BranchModel {
        final double[] lo = xLo.clone(), hi = xHi.clone();
        final double[] birthLo, birthHi, deathLo, deathHi;
        final int[] paddingLo = nLeftNRightFlanksLo.clone(), paddingHi = nLeftNRightFlanksHi.clone();
        final int[] transfer = hiLoIdxs4Transfer.clone();
        final double dx = dXbin, split = tc, step = dtMax, drift = grid.getDrift(), diffusion = grid.getDiffusion();
        final double psi = fossilSamplingRate, rho = presentSamplingProbability, sd;

        // Snapshot numerical curves, including links inherited from the other regime.
        BranchModel(double sd, Rates rates) {
            this.sd = sd;
            birthLo = rates.birthLo.clone();
            birthHi = rates.birthHi.clone();
            deathLo = rates.deathLo.clone();
            deathHi = rates.deathHi.clone();
        }

        // Branches in this regime share the grid, transport, rates, and observation error.
        boolean matches(double observationSD, Rates rates) {
            return sd == observationSD && psi == fossilSamplingRate && rho == presentSamplingProbability
                    && dx == dXbin && split == tc && step == dtMax && drift == grid.getDrift()
                    && diffusion == grid.getDiffusion() && Arrays.equals(lo, xLo) && Arrays.equals(hi, xHi)
                    && Arrays.equals(paddingLo, nLeftNRightFlanksLo) && Arrays.equals(paddingHi, nLeftNRightFlanksHi)
                    && Arrays.equals(transfer, hiLoIdxs4Transfer)
                    && Arrays.equals(birthLo, rates.birthLo) && Arrays.equals(birthHi, rates.birthHi)
                    && Arrays.equals(deathLo, rates.deathLo) && Arrays.equals(deathHi, rates.deathHi);
        }
    }

    private BranchModel model, storedModel, focalModel, storedFocalModel;
    private Branch[] branches, storedBranches;
    private double[] storedScales;
    private double[][][] spareLo, spareHi;
    private boolean[] switched;

    // Snapshot keys and scalar factors eagerly. Endpoint rows are saved only when overwritten.
    @Override
    public void store() {
        super.store();
        storedModel = model;
        storedFocalModel = focalModel;
        storedBranches = branches.clone();
        storedScales = logNormalizationFactors.clone();
        Arrays.fill(switched, false);
    }

    // Only the first write to an accepted endpoint switches storage. A second evaluation of
    // this proposal may overwrite its own rows; it must never switch back to the accepted rows.
    private void prepareWrite(int i) {
        if (storedBranches != null && storedBranches[i] != null && !switched[i]) {
            if (spareLo[i] == null) {
                spareLo[i] = new double[nDimensions][2 * nXbinsLo];
                spareHi[i] = new double[nDimensions][2 * nXbinsHi];
            }
            swapRows(i);
            switched[i] = true;
        }
        branches[i] = null;
        logNormalizationFactors[i] = 0;
        for (double[] row : esDsLo[i]) Arrays.fill(row, 0);
        for (double[] row : esDsHi[i]) Arrays.fill(row, 0);
    }

    // Keep fine and coarse rows together: a crossing branch writes both during integration.
    private void swapRows(int i) {
        double[][] lo = esDsLo[i], hi = esDsHi[i];
        esDsLo[i] = spareLo[i];
        esDsHi[i] = spareHi[i];
        spareLo[i] = lo;
        spareHi[i] = hi;
    }

    // BEAST restores the scalar in Distribution. Restore the endpoint rows, local scales
    // and the model they were computed under without re-integrating any accepted branch.
    @Override
    public void restore() {
        super.restore();
        if (storedBranches != null) {
            for (int i = 0; i < switched.length; i++)
                if (switched[i]) swapRows(i);
            branches = storedBranches;
            logNormalizationFactors = storedScales;
            model = storedModel;
            focalModel = storedFocalModel;
        }
        releaseSnapshot();
    }

    @Override
    protected void accept() {
        super.accept();
        releaseSnapshot();
    }

    // Old endpoint arrays remain available as spare rows for the next proposal.
    private void releaseSnapshot() {
        storedBranches = null;
        storedScales = null;
        storedModel = null;
        storedFocalModel = null;
    }

    @Override
    public synchronized void initAndValidate() {

        // Release any existing or newly allocated FFT resources if initialization fails.
        try {
            validateObservations(treeInput.get());
            initializeGrid();
            super.initAndValidate(); // read dimensions and allocate FFT resources
            if (!refreshSamplingParameters())
                throw new IllegalArgumentException("QuaSSE sampling inputs must be scalar, with finite "
                        + "fossilSamplingRate >= 0 and presentSamplingProbability in [0,1].");
            resolveConditioning();
            validateSamplingTree();
            if (!refreshStartingAge())
                throw new IllegalArgumentException("Origin must be finite, scalar, and at least the tree root age.");
            String integration = integrationBackendInput.get();
            if (!"java".equals(integration) && !"native".equals(integration))
                throw new IllegalArgumentException("integrationBackend must be java or native.");
            if ("native".equals(integration)) {
                if (!"fftw".equals(fftBackendInput.get()))
                    throw new IllegalArgumentException("Native integration requires fftBackend=fftw.");
                nativeLo = new QuaSSENativeIntegrator(nXbinsLo, nDimensionsE + nDimensionsD);
                nativeHi = new QuaSSENativeIntegrator(nXbinsHi, nDimensionsE + nDimensionsD);
            }
            int budget = Math.max(1, ProgramStatus.m_nThreads);
            if (maxNrOfThreadsInput.get() > 0) budget = Math.min(budget, maxNrOfThreadsInput.get());
            branchWorkers = useThreadsInput.get() && nativeLo != null ? Math.min(tree.getLeafNodeCount(), budget) : 1;
            int nNodes = tree.getNodeCount();

            logNormalizationFactors = new double[nNodes];

            global = new Rates(q2mLambdaInput.get(), q2mMuInput.get());
            configureSubtree();
            q2d = q2dInput.get();

            scratchLo = new double[nNodes][nDimensions][2 * nXbinsLo]; // for real and complex part after FFT using JTransforms
            scratchHi = new double[nNodes][nDimensions][2 * nXbinsHi]; // for real and complex part after FFT using JTransforms

            populateMacroevolParams();

            int nDimensionsFFT = nDimensions;
            initializeEsDs(nNodes, nDimensionsFFT, nXbinsLo, nXbinsHi);

            populateTipsEsDs(nDimensionsFFT, nXbinsHi, true, false);
            model = focalModel = null;
            releaseSnapshot();
            branches = new Branch[nNodes];
            spareLo = new double[nNodes][][];
            spareHi = new double[nNodes][][];
            switched = new boolean[nNodes];
        } catch (RuntimeException | Error failure) {
            close();
            throw failure;
        }
    }

    // Resolve configuration once; omission of both sampling flags preserves historical behavior.
    // Supplying only the rho flag must not implicitly enable the other condition.
    private void resolveConditioning() {
        conditionOnRoot = conditionOnRootInput.get();
        if (conditionOnRoot && startTraitDistributionInput.get() != null)
            throw new IllegalArgumentException("startTraitDistribution currently requires conditionOnRoot=false.");
        Boolean any = conditionOnSamplingInput.get(), living = conditionOnRhoSamplingInput.get();
        conditionOnSampling = any == null ? living == null : any;
        conditionOnRhoSampling = Boolean.TRUE.equals(living);
        if (conditionOnSampling && conditionOnRhoSampling)
            throw new IllegalArgumentException("Only one sampling condition may be true.");
        if (conditionOnRoot ? originInput.get() != null : originInput.get() == null)
            throw new IllegalArgumentException("Supply origin exactly when conditionOnRoot=false.");
        if (!dynamicallyAdjustDt && (!conditionOnRoot || conditionOnRhoSampling))
            throw new IllegalArgumentException("Origin and rho conditioning require dynDt=true.");
    }

    // An origin proposal changes the interval, not the initialized grid or its prior support.
    private boolean refreshStartingAge() {
        if (conditionOnRoot) {
            startingAge = tree.getRoot().getHeight();
            return true;
        }
        RealParameter origin = originInput.get();
        if (origin == null || origin.getDimension() != 1) return false;
        startingAge = origin.getValue();
        return Double.isFinite(startingAge) && startingAge >= tree.getRoot().getHeight();
    }

    // Root/rho conditioning needs a living observation on each daughter, not just anywhere.
    private boolean hasLivingDescendant(Node node) {
        if (node.isLeaf()) return node.getHeight() == 0 && !node.isDirectAncestor();
        for (Node child : node.getChildren()) if (hasLivingDescendant(child)) return true;
        return false;
    }

    // Read live parameters on every evaluation, including clean values restored after rejection.
    // Null inputs retain the legacy defaults and remain distinguishable for the dynDt requirement.
    private boolean refreshSamplingParameters() {
        RealParameter psi = fossilSamplingRateInput.get(), rho = presentSamplingProbabilityInput.get();
        if ((psi != null && psi.getDimension() != 1) || (rho != null && rho.getDimension() != 1))
            return false;
        fossilSamplingRate = psi == null ? 0 : psi.getValue();
        presentSamplingProbability = rho == null ? 1 : rho.getValue();
        return Double.isFinite(fossilSamplingRate) && fossilSamplingRate >= 0
                && Double.isFinite(presentSamplingProbability)
                && presentSamplingProbability >= 0 && presentSamplingProbability <= 1;
    }

    // Match labels before inspecting values: NaN marks an unmeasured sample, so its key still counts.
    // Checking before grid construction also prevents measurements from other trees setting the range.
    private void validateObservations(Tree samplingTree) {
        if (!(q2dInput.get() instanceof GaussianTipObservationModel observations)) return;
        RealParameter traits = observations.quTraitsInput.get();
        List<String> keys = traits.getKeysList();
        var unmatched = new LinkedHashSet<>(keys);
        for (Node node : samplingTree.getNodesAsArray()) {
            if (node.isLeaf() && !unmatched.remove(node.getID()))
                throw new IllegalArgumentException("Missing trait key for sample '" + node.getID() + "'.");
        }
        if (!unmatched.isEmpty())
            throw new IllegalArgumentException("quTraits contains taxon '" + unmatched.iterator().next()
                    + "', which is absent from the tree.");

        boolean hasMeasurement = false;
        for (int i = 0; i < keys.size(); ++i) {
            double value = traits.getArrayValue(i);
            if (Double.isInfinite(value))
                throw new IllegalArgumentException("Infinite trait measurement for sample '" + keys.get(i) + "'.");
            if (!Double.isNaN(value)) hasMeasurement = true;
        }
        if (!hasMeasurement)
            throw new IllegalArgumentException("QuaSSE requires at least one measured trait among sampled taxa.");
    }

    // BEAST represents an ancestor observation by an exactly zero-length leaf, not a unary node.
    // Validate that encoding before using binary-node helpers; repeat after tree proposals.
    private void validateSamplingTree() {
        hasFossils = hasTerminalFossils = hasBifurcations = false;
        boolean hasLivingSample = false;
        for (Node node : tree.getNodesAsArray()) {
            if (!Double.isFinite(node.getHeight()) || node.getHeight() < 0
                    || (!node.isRoot() && node.getHeight() > node.getParent().getHeight()))
                throw new IllegalArgumentException("Invalid age or branch length at node " + node.getID());
            if (node.isLeaf()) {
                if (node.getHeight() == 0 && !node.isDirectAncestor()) hasLivingSample = true;
                if (node.getHeight() > 0) {
                    hasFossils = true;
                    if (!node.isDirectAncestor()) hasTerminalFossils = true;
                }
                if (node.isDirectAncestor() && node.getHeight() == 0)
                    throw new IllegalArgumentException("Ancestor observations must have positive age: " + node.getID());
            } else {
                if (!node.isFake()) hasBifurcations = true;
                if (node.getChildCount() != 2)
                    throw new IllegalArgumentException("QuaSSE requires binary nodes: " + node.getID());
                if (node.getLeft().isDirectAncestor() && node.getRight().isDirectAncestor())
                    throw new IllegalArgumentException("Ambiguous pair of ancestor leaves at node " + node.getID());
            }
        }
        if (conditionOnRoot && (tree.getRoot().isLeaf() || tree.getRoot().isFake()))
            throw new IllegalArgumentException("QuaSSE requires an ordinary bifurcating root, without a stem.");
        if (conditionOnRoot && conditionOnRhoSampling
                && (!hasLivingDescendant(tree.getRoot().getLeft())
                || !hasLivingDescendant(tree.getRoot().getRight())))
            throw new IllegalArgumentException("Root/rho conditioning needs living samples on both sides.");
        if (!hasLivingSample)
            throw new IllegalArgumentException("QuaSSE requires a living sample at age zero; fossil-only trees "
                    + "need a present-age offset and are not supported.");
        if (!dynamicallyAdjustDt && (hasFossils || fossilSamplingRateInput.get() != null
                || presentSamplingProbabilityInput.get() != null))
            throw new IllegalArgumentException("QuaSSE fossil events and explicit sampling inputs require dynDt=true.");
    }

    // Own only the generated grid; explicit grids retain caller-controlled initialization.
    // Attaching through Input registers it for ordinary BEAST dependency discovery before MCMC starts.
    private void initializeGrid() {
        QuaSSEGrid supplied = gridInput.get();
        if (supplied == null || supplied == automaticGrid) {
            if (driftInput.get() == null || diffusionInput.get() == null)
                throw new IllegalArgumentException("Without an explicit grid, QuaSSE requires drift and diffusion.");
            if (!(q2dInput.get() instanceof GaussianTipObservationModel normal))
                throw new IllegalArgumentException("Automatic grids require GaussianTipObservationModel; "
                        + "supply an explicit grid for other links.");
            if (automaticGrid == null) automaticGrid = new QuaSSEGrid();
            // Reinitialization may switch conditioning modes; clear the previous time source.
            automaticGrid.initByName("tree", conditionOnRootInput.get() ? treeInput.get() : null,
                    "origin", conditionOnRootInput.get() ? null : originInput.get(),
                    "traits", normal.quTraitsInput.get(), "drift", driftInput.get(), "diffusion", diffusionInput.get());
            gridInput.setValue(automaticGrid, this);
        } else {
            if (conditionOnRootInput.get()) {
                if (supplied.treeInput.get() != treeInput.get() || supplied.originInput.get() != null)
                    throw new IllegalArgumentException("Root-conditioned grid must reference the likelihood's tree only.");
            } else if (originInput.get() == null || supplied.originInput.get() != originInput.get()
                    || supplied.treeInput.get() != null) {
                throw new IllegalArgumentException("Origin-conditioned grid must reference the likelihood's origin only.");
            }
            // Reinitialization can follow direct edits or failed configuration checks, without
            // BEAST notifications. Recompute controls even if the parameter reference is unchanged.
            supplied.requiresRecalculation();
            // Serialization may expose the generated grid and the same parameter references twice.
            if ((driftInput.get() != null && driftInput.get() != supplied.driftInput.get())
                    || (diffusionInput.get() != null && diffusionInput.get() != supplied.diffusionInput.get()))
                throw new IllegalArgumentException(
                        "Likelihood drift/diffusion must reference the explicit grid's inputs.");
        }
    }

    // Also called by parent initialization: release old resolution-specific resources before resizing.
    @Override
    public synchronized void close() {
        closeWorkers();
        if (nativeLo != null) nativeLo.close();
        if (nativeHi != null) nativeHi.close();
        if (nativeELo != null) nativeELo.close();
        if (nativeEHi != null) nativeEHi.close();
        nativeLo = nativeHi = nativeELo = nativeEHi = null;
        fossilELo = fossilEHi = scratchELo = scratchEHi = fftBufferELo = fftBufferEHi = null;
        super.close();
    }

    // All traversals drain their tasks before releasing the likelihood to close or reinitialize.
    private void closeWorkers() {
        if (traversal != null) traversal.close();
        if (workspaces != null)
            for (Workspace workspace : workspaces)
                if (workspace != null) workspace.close();
        traversal = null;
        workspaces = null;
    }

    // Validate fixed XML inputs even if the sampled indicator starts off.
    private void configureSubtree() {
        TaxonSet taxa = subtreeTaxaInput.get();
        BooleanParameter enabled = useSubtreeRatesInput.get();
        boolean override = subtreeLambdaInput.get() != null || subtreeMuInput.get() != null;
        if ((taxa != null) != override || (taxa == null && enabled != null))
            throw new IllegalArgumentException("Supply subtreeTaxa with subtreeLambda and/or subtreeMu.");
        if (enabled != null && enabled.getDimension() != 1)
            throw new IllegalArgumentException("useSubtreeRates must be a scalar.");
        anchors = taxa == null ? Set.of() : new LinkedHashSet<>(taxa.asStringList());
        if (taxa != null && (anchors.size() < 2 || anchors.size() != taxa.asStringList().size()
                || !Arrays.asList(tree.getTaxaNames()).containsAll(anchors)))
            throw new IllegalArgumentException("subtreeTaxa must name at least two distinct sampled taxa in the tree.");
        focal = override ? new Rates(subtreeLambdaInput.get(), subtreeMuInput.get()) : null;
        focalBranches = override ? new boolean[tree.getNodeCount()] : null;
        // BEAST can restore a different tree or switch after parsing the XML.
        // Resolve the stem in calculateLogP() with the state being evaluated.
        focalStem = null;
    }

    // Walk back over observations on the same lineage: a sampled ancestor divides a BEAST
    // edge but does not create a biological split. Re-resolve after topology moves and rejection.
    private boolean locateSubtree() {
        focalStem = null;
        if (focal == null || (useSubtreeRatesInput.get() != null && !useSubtreeRatesInput.get().getValue()))
            return true;
        Node stem = TreeUtils.getCommonAncestorNode(tree, anchors);
        if (stem == null) return false;
        while (!stem.isRoot() && stem.getParent().isFake()) stem = stem.getParent();
        if (stem.isRoot()) return false;
        focalStem = stem;
        Arrays.fill(focalBranches, false);
        for (Node node : stem.getAllChildNodesAndSelf()) focalBranches[node.getNr()] = true;
        return true;
    }

    @Override
    public void populateMacroevolParams() {
        global.refresh();
        if (focalStem != null) focal.refresh();
    }

    @Override
    protected void initializeEsDs(int nNodes, int nDimensionsFFT, int nXbinsLo, int nXbinsHi) {
        esDsLo = new double[nNodes][nDimensionsFFT][2 * nXbinsLo]; // 2 * for real and complex part after FFT
        esDsHi = new double[nNodes][nDimensionsFFT][2 * nXbinsHi];

        fftBufferEsDsLo = new double[nNodes][nDimensionsFFT][2 * nXbinsLo]; // 2 * for real and complex part after FFT
        fftBufferEsDsHi = new double[nNodes][nDimensionsFFT][2 * nXbinsHi];
    }

    @Override
    protected void populateTipsEsDs(int nDimensionsFFT, int nXbinsHi, boolean ignoreRefresh, boolean jtransforms) {
        for (Node tip : tree.getExternalNodes())
            populateTip(tip, nDimensionsFFT, ignoreRefresh, jtransforms);
    }

    // Initialize the observation on both grids before integrating this tip's branch.
    private void populateTip(Node tip, int nDimensionsFFT, boolean ignoreRefresh, boolean jtransforms) {
        String tipName = tip.getID();
        int nodeIdx = tip.getNr();

        for (int i=0; i < nDimensionsFFT; i++) {
            // E's
            if (i == 0) {
                // Living boundary E(x,0) = 1 − ρ; fossil boundaries are set during evaluation.
                Arrays.fill(esDsHi[nodeIdx][i], 0);
                Arrays.fill(esDsLo[nodeIdx][i], 0);
                if (tip.getHeight() == 0) {
                    int stride = jtransforms ? 1 : 2;
                    for (int j = 0; j < nUsefulXbinsHi; j++)
                        esDsHi[nodeIdx][i][stride * j] = 1 - presentSamplingProbability;
                    for (int j = 0; j < nUsefulXbinsLo; j++)
                        esDsLo[nodeIdx][i][stride * j] = 1 - presentSamplingProbability;
                }
            }

            // D's (initialize both just in case tip is non-contemporaneous and t > tc)
            else {
                // high res
                esDsHi[nodeIdx][i] = q2d.getY(xHi, esDsHi[nodeIdx][i], nLeftNRightFlanksHi, tipName, ignoreRefresh);

                // low res (just for debugging)
                esDsLo[nodeIdx][i] = q2d.getY(xLo, esDsLo[nodeIdx][i], nLeftNRightFlanksLo, tipName, ignoreRefresh);

                if (!jtransforms) {
                    SSEUtils.everyOtherExpandInPlace(esDsHi[nodeIdx][i]);
                    SSEUtils.everyOtherExpandInPlace(esDsLo[nodeIdx][i]);
                }
            }
        }

        // Only the grid at the observation's age is used; an unused coarse density may underflow.
        boolean lowRes = tip.getHeight() >= tc;
        double dsSum = 0;
        for (double d : (lowRes ? esDsLo : esDsHi)[nodeIdx][1]) dsSum += d;
        if (!(dsSum > 0) || !Double.isFinite(dsSum))
            throw new ArithmeticException("Invalid observation density for " + tipName
                    + " on the " + (lowRes ? "coarse" : "fine")
                    + " grid; check observation SD and trait spacing.");
    }

    // Initialize actual sample events after support checks, keeping scalar factors in log space.
    // Virtual leaves store only g; their ψ factor and continuing D are handled at the parent event.
    private void initializeSampleEvents() {
        for (Node tip : tree.getExternalNodes()) {
            if (tip.isDirectAncestor()) continue;
            int nodeIdx = tip.getNr();
            if (tip.getHeight() == 0) {
                logNormalizationFactors[nodeIdx] = Math.log(presentSamplingProbability);
                continue;
            }
            // E is independent of the observed subtree. Restart at the present for every fossil,
            // using the same steps and transport as pruning, but without likelihood normalization.
            boolean lowRes = tip.getHeight() >= tc;
            double[] e = probabilityAtAge(tip.getHeight(), fossilSamplingRate, ratesAt(nodeIdx));
            double[][] rows = (lowRes ? esDsLo : esDsHi)[nodeIdx];
            System.arraycopy(e, 0, rows[0], 0, e.length);
            // A terminal non-removing fossil contributes ψ g E: its continuation is unobserved.
            for (int i = 0; i < (lowRes ? nUsefulXbinsLo : nUsefulXbinsHi); ++i)
                rows[1][2 * i] *= e[2 * i];
            logNormalizationFactors[nodeIdx] = Math.log(fossilSamplingRate);
        }
    }

    // A dated-tip proposal can introduce the first fossil after initialization.
    private void ensureProbabilityWorkspace() {
        if (fossilELo != null) return;
        // Publish the workspace only after both resolutions have been allocated.
        double[][] eLo = new double[1][2 * nXbinsLo];
        double[][] eHi = new double[1][2 * nXbinsHi];
        double[][] scratchLo = new double[1][2 * nXbinsLo];
        double[][] scratchHi = new double[1][2 * nXbinsHi];
        double[][] bufferLo = new double[1][2 * nXbinsLo];
        double[][] bufferHi = new double[1][2 * nXbinsHi];
        if (nativeLo != null) {
            QuaSSENativeIntegrator lo = new QuaSSENativeIntegrator(nXbinsLo, 1);
            try {
                nativeEHi = new QuaSSENativeIntegrator(nXbinsHi, 1);
            } catch (RuntimeException | Error failure) {
                lo.close();
                throw failure;
            }
            nativeELo = lo;
        }
        scratchELo = scratchLo;
        scratchEHi = scratchHi;
        fftBufferELo = bufferLo;
        fftBufferEHi = bufferHi;
        fossilEHi = eHi;
        fossilELo = eLo;
    }

    // E and Q share the same equation: Q uses zero sampling rate because fossils do not remove
    // lineages. Restart from 1-rho; transfer at tc before evaluating an endpoint exactly at tc.
    private double[] probabilityAtAge(double age, double samplingRate, Rates rates) {
        ensureProbabilityWorkspace();
        Arrays.fill(fossilELo[0], 0);
        Arrays.fill(fossilEHi[0], 0);
        boolean lowRes = age >= tc;
        double[][] initial = tc == 0 ? fossilELo : fossilEHi;
        int useful = tc == 0 ? nUsefulXbinsLo : nUsefulXbinsHi;
        for (int i = 0; i < useful; ++i) initial[0][2 * i] = 1 - presentSamplingProbability;
        if (tc > 0) {
            integrateSegment(fossilEHi, scratchEHi, fftBufferEHi, Math.min(age, tc),
                    true, dtMax, false, false, nativeEHi, samplingRate, null, rates);
            if (lowRes)
                SSEUtils.hiToLoTransferInPlace(fossilEHi[0], fossilELo[0], hiLoIdxs4Transfer, false);
        }
        if (lowRes)
            integrateSegment(fossilELo, scratchELo, fftBufferELo, age - tc,
                    true, dtMax, true, false, nativeELo, samplingRate, null, rates);
        return (lowRes ? fossilELo : fossilEHi)[0];
    }

    @Override
    protected void startRecursionAtRootNode(Node rootNode, boolean forceRecalcKernel, boolean jtransforms) {
        processInternalNode(rootNode, forceRecalcKernel, jtransforms);
        finishRoot(rootNode, forceRecalcKernel, jtransforms);
    }

    // Continue from the freshly merged root through the optional stem, then prepare root weights.
    private void finishRoot(Node rootNode, boolean forceRecalcKernel, boolean jtransforms) {
        int rootIdx = rootNode.getNr();
        double rootHeight = conditionOnRoot ? rootNode.getHeight() : startingAge;
        // A zero-length stem is exactly the identity; it adds no event or normalization.
        if (!conditionOnRoot && startingAge > rootNode.getHeight())
            processInterval(rootIdx, rootNode.getHeight(), startingAge, forceRecalcKernel, jtransforms, null);

        // we're done pruning, let's deal with the prior probs at root now
        double[][] esDsAtRoot;
        double dxAtRightRes;
        int nXBinsRightRes, nUsefulXBinsRightRes;
        if (rootHeight >= tc) {
            esDsAtRoot = esDsLo[rootIdx];
            dxAtRightRes = dXbin;
            nXBinsRightRes = nXbinsLo;
            nUsefulXBinsRightRes = nUsefulXbinsLo;
            got2LowRes = true;
        } else {
            esDsAtRoot = esDsHi[rootIdx];
            dxAtRightRes = dXbin / hiLoRatio;
            nXBinsRightRes = nXbinsHi;
            nUsefulXBinsRightRes = nUsefulXbinsHi;
            got2LowRes = false;
        }

        if (priorProbsAtRoot == null || priorProbsAtRoot.length != nUsefulXBinsRightRes)
            priorProbsAtRoot = new double[nUsefulXBinsRightRes];

        if (startTraitDistributionInput.get() != null)
            populateStartTraitWeights(got2LowRes ? xLo : xHi, dxAtRightRes);
        else if (conditionOnRoot)
            populatePriorProbAtRoot(esDsAtRoot[1], dxAtRightRes, nXBinsRightRes, nUsefulXBinsRightRes,
                    rootPriorType, jtransforms);
        else {
            // Origin weights are densities on useful bins. Common scaling of D cancels in
            // Observed weights; these are comparison weights, not a data-independent prior.
            double sum = 0;
            for (int i = 0; i < nUsefulXBinsRightRes; ++i) {
                priorProbsAtRoot[i] = rootPriorType.equals(FLAT) ? 1 : esDsAtRoot[1][jtransforms ? i : 2 * i];
                sum += priorProbsAtRoot[i];
            }
            if (!(sum > 0) || !Double.isFinite(sum))
                throw new ArithmeticException("Invalid origin trait weights.");
            for (int i = 0; i < nUsefulXBinsRightRes; ++i) priorProbsAtRoot[i] /= sum * dxAtRightRes;
        }
    }

    // Midpoint densities retain their absolute scale: dividing by their grid sum would
    // change the prior. Only D's numerator is truncated; success probabilities are extended
    // constantly beyond the outer cell edges, using the nearest useful-bin value on each side.
    private void populateStartTraitWeights(double[] x, double dx) {
        ParametricDistribution prior = startTraitDistributionInput.get();
        startTraitLogScale = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < x.length; ++i) {
            double value = prior.logDensity(x[i]);
            if (Double.isNaN(value) || value == Double.POSITIVE_INFINITY)
                throw new ArithmeticException("Invalid or infinite startTraitDistribution density at x=" + x[i]
                        + ". Check distribution parameters and grid placement (including singular support boundaries).");
            priorProbsAtRoot[i] = value;
            startTraitLogScale = Math.max(startTraitLogScale, value);
        }
        if (!Double.isFinite(startTraitLogScale))
            throw new ArithmeticException("No positive startTraitDistribution density on the grid; adjust its range/resolution.");
        for (int i = 0; i < x.length; ++i)
            priorProbsAtRoot[i] = Math.exp(priorProbsAtRoot[i] - startTraitLogScale);
        // BEAST's density applies offset, but its CDF does not. Subtract it explicitly
        // when calling the underlying CDF. Avoid infinite endpoints: some BEAST CDFs fail there.
        try {
            startTraitLeftMass = startTraitCDF(prior, x[0] - dx / 2);
            startTraitRightMass = 1 - startTraitCDF(prior, x[x.length - 1] + dx / 2);
        } catch (MathException failure) {
            throw new ArithmeticException("Cannot evaluate startTraitDistribution tails: " + failure.getMessage());
        }
        if (!Double.isFinite(startTraitLeftMass) || !Double.isFinite(startTraitRightMass)
                || startTraitLeftMass < 0 || startTraitLeftMass > 1
                || startTraitRightMass < 0 || startTraitRightMass > 1)
            throw new ArithmeticException("Invalid startTraitDistribution tail probabilities.");
    }

    private static double startTraitCDF(ParametricDistribution prior, double x) throws MathException {
        x -= prior.getOffset();
        // BEAST 2.7 compatibility: Uniform's CDF exceeds one above its support, and
        // LogNormal's CDF takes log(x) even for x<=0. Remove these cases when upstream
        // handles support boundaries; the formulas here are the exact respective CDFs.
        if (prior instanceof Uniform uniform)
            return Math.max(0, Math.min(1, (x - uniform.lowerInput.get())
                    / (uniform.upperInput.get() - uniform.lowerInput.get())));
        if (prior instanceof LogNormalDistributionModel && x <= 0) return 0;
        return prior.getDistribution().cumulativeProbability(x);
    }

    // Nonnegative contributions arrive in log space; -infinity represents an exact zero.
    private static double logAdd(double a, double b) {
        if (a == Double.NEGATIVE_INFINITY) return b;
        if (b == Double.NEGATIVE_INFINITY) return a;
        double high = Math.max(a, b);
        return high + Math.log1p(Math.exp(Math.min(a, b) - high));
    }

    @Override
    protected void processInternalNode(Node aNode, boolean forceRecalcKernel, boolean jtransforms) {

        // debugging
        // System.out.println("\nDoing node " + aNode.getID());

        // recur if internal node or sampled ancestor
        if (!aNode.isLeaf()) {
            if (aNode.isFake()) {
                Node continuing = aNode.getNonDirectAncestorChild();
                processInternalNode(continuing, forceRecalcKernel, jtransforms);
                double[][][] rows = aNode.getHeight() >= tc ? esDsLo : esDsHi;
                int useful = aNode.getHeight() >= tc ? nUsefulXbinsLo : nUsefulXbinsHi;
                double[][] parent = rows[aNode.getNr()], child = rows[continuing.getNr()];
                double[] observation = rows[aNode.getDirectAncestorChild().getNr()][1];
                // An ancestor contributes ψ g Dcontinuing, with no λ or extra E factor.
                // Copy E unchanged; the virtual leaf has no branch calculation or likelihood scale.
                for (int i = 0; i < useful; ++i) {
                    int j = jtransforms ? i : 2 * i;
                    parent[0][j] = child[0][j];
                    parent[1][j] = child[1][j] * observation[j];
                }
                logNormalizationFactors[aNode.getNr()] += Math.log(fossilSamplingRate);
            } else {
                for (Node childNode: aNode.getChildren()) {
                    processInternalNode(childNode, forceRecalcKernel, jtransforms); // recur
                }

                // after recursion, prepare initial conditions for integrating this node
                mergeChildrenNodes(aNode, jtransforms);
            }
        }

        // unless we're at the root, now we integrate this branch
        if (!aNode.isRoot())
            processInterval(aNode.getNr(), aNode.getHeight(), aNode.getParent().getHeight(),
                    forceRecalcKernel, jtransforms, null);
    }

    // Propagate one node row backwards over an age interval, retaining the existing resolution
    // transition and accumulating each normalization in that row's scale exactly once.
    final void processInterval(int nodeIdx, double startTime, double endTime,
            boolean forceRecalcKernel, boolean jtransforms, Workspace workspace) {
        double branchLength2Integrate = endTime - startTime;

        /*
         * Sorting out E's and D's prior to integration
         * (1) Grabbing esDs and scratch depending on resolution
         * (2) Calculating normalization factor
         * (3) Storing normalization factor to unnormalize at the very end of pruning
         * (4) Normalize DsThis is done only once if node is already at low, rather than
         * at every loop of the while block below
         */
        double[][] esDsAtNode, scratchAtNode;

        // Debugging
        // System.out.println("Log-normalization factor at start of branch = " + logNormalizationFactors[nodeIdx]);
//        // option 0: (rare) branch starts at tc (all low-res)
//        if (startTime == tc) {
//            for (int ithDim=0; ithDim<nDimensions; ithDim++)
//                SSEUtils.hiToLoTransferInPlace(esDsHi[nodeIdx][ithDim], esDsLo[nodeIdx][ithDim], hiLoIdxs4Transfer);
//            esDsAtNode = esDsLo[nodeIdx];
//            scratchAtNode = scratchLo[nodeIdx];
//        }

        // option 1: entire branch might already be > tc (all low-res)
        // note that here the high to low res transfer should have already happened
        if (startTime >= tc) {
            esDsAtNode = esDsLo[nodeIdx];
            scratchAtNode = scratchLo[nodeIdx];

            // debugging
            // System.out.println("OPTION 1: E's size should be 2 * low-res = " + esDsAtNode[0].length);
            // System.out.println("Unnormalized D's at low-res = " + Arrays.toString(esDsAtNode[1]));

            // normalize and record normalization factor before integration
            // logNormalizationFactors[nodeIdx] = normalizeDs(esDsAtNode[1], dXbin); // normalize D's and returns factor, which we record
            logNormalizationFactors[nodeIdx] += normalizeDs(nodeIdx, true, jtransforms); // normalize D's and returns factor, which we record

            // now integrate whole branch
            integrateLength(nodeIdx, esDsAtNode, scratchAtNode, branchLength2Integrate, dynamicallyAdjustDt,
                    dtMax, true, forceRecalcKernel, jtransforms, workspace);
        }

        // option 2: entire branch < tc (all high-res)
        else if ((startTime + branchLength2Integrate) < tc) {
            esDsAtNode = esDsHi[nodeIdx];
            scratchAtNode = scratchHi[nodeIdx];

            // debugging
            // System.out.println("OPTION 2: E's size should be 4 * low-res = " + esDsAtNode[0].length);
            // System.out.println("Unnormalized D's at low-res = " + Arrays.toString(esDsAtNode[1]));

            // normalize and record normalization factor before integration
            // logNormalizationFactors[nodeIdx] = normalizeDs(esDsAtNode[1], dXbin/hiLoRatio); // normalize D's and returns factor, which we record
            logNormalizationFactors[nodeIdx] += normalizeDs(nodeIdx, false, jtransforms); // normalize D's and returns factor, which we record

            // now integrate whole branch (again, normalization and adding to logNormalizationFactors inside)
            integrateLength(nodeIdx, esDsAtNode, scratchAtNode, branchLength2Integrate, dynamicallyAdjustDt,
                    dtMax, false, forceRecalcKernel, jtransforms, workspace);
        }

        // option 3: tc happens inside branch (tip-end part in high-res, root-end part in low-res)
        else {
            esDsAtNode = esDsHi[nodeIdx]; // copying address, so whatever happens to esDsAtNode, happens to esDsHi[nodeIdx]
            scratchAtNode = scratchHi[nodeIdx];

            // debugging
            // System.out.println("OPTION 3: E's size should be 2 * 4 * low-res = " + esDsAtNode[0].length);
            // System.out.println("Unnormalized D's at high-res = " + Arrays.toString(esDsAtNode[1]));

            // normalize and record normalization factor before integration
            // logNormalizationFactors[nodeIdx] = normalizeDs(esDsAtNode[1], dXbin/hiLoRatio); // normalize D's and returns factor, which we record

            // System.out.println("calling normalize before integration");
            logNormalizationFactors[nodeIdx] += normalizeDs(nodeIdx, false, jtransforms); // normalize D's and returns factor, which we record

            // high res part
            double lenHi = tc - startTime;

            // debugging
            // System.out.println("high-res part, lenHi = " + lenHi);
            // System.out.println("calling normalize inside integration in high res");
            integrateLength(nodeIdx, esDsAtNode, scratchAtNode, lenHi, dynamicallyAdjustDt,
                    dtMax, false, forceRecalcKernel, jtransforms, workspace); // normalization and adding to logNormalizationFactors inside

            // normalize and record normalization factor before integration at low res
            // logNormalizationFactors[nodeIdx] += normalizeDs(esDsAtNode[1], dXbin/hiLoRatio);

            // debugging
            // System.out.println("Log-normalization factors after high-res part = " + logNormalizationFactors[nodeIdx]);

            // transferring high-res esDs to low-res esDs
            for (int ithDim=0; ithDim<nDimensions; ithDim++)
                SSEUtils.hiToLoTransferInPlace(esDsHi[nodeIdx][ithDim], esDsLo[nodeIdx][ithDim], hiLoIdxs4Transfer, jtransforms);

            esDsAtNode = esDsLo[nodeIdx]; // copying address, so whatever happens to esDsAtNode, happens to esDsHi[nodeIdx]
            scratchAtNode = scratchLo[nodeIdx];

            // low res part
            double lenLo = branchLength2Integrate - lenHi;

            // debugging
            // System.out.println("low-res part, lenLo = " + lenLo);
            // System.out.println("calling normalize after integration in low res");
            integrateLength(nodeIdx, esDsAtNode, scratchAtNode, lenLo, dynamicallyAdjustDt,
                    dtMax, true, forceRecalcKernel, jtransforms, workspace);
        }
    }

    // Choose the native owner and kernel destination for this grid, then normalize the endpoint.
    final void integrateLength(int nodeIdx, double[][] rows, double[][] scratch, double length,
            boolean dynamicallyAdjust, double maxDt, boolean lowRes, boolean forceRecalcKernel,
            boolean jtransforms, Workspace workspace) {
        // An empty interval is the identity, including branch ends exactly at tc.
        if (length == 0) return;
        QuaSSENativeIntegrator owner = lowRes ? nativeLo : nativeHi;
        double[] spectrumCopy = null;
        if (workspace != null) {
            owner = lowRes ? workspace.lo : workspace.hi;
            spectrumCopy = lowRes ? workspace.spectrumLo : workspace.spectrumHi;
        }
        double segmentScale = integrateSegment(rows, scratch, (lowRes ? fftBufferEsDsLo : fftBufferEsDsHi)[nodeIdx],
                length, dynamicallyAdjust, maxDt, lowRes, forceRecalcKernel, owner, fossilSamplingRate, spectrumCopy, ratesAt(nodeIdx));
        logNormalizationFactors[nodeIdx] += segmentScale + normalizeDs(nodeIdx, lowRes, jtransforms);
    }

    // Return the log scale removed from the likelihood D row during this segment.
    // This shares timestep selection, kernels and Strang ordering without inventing a D row for E.
    private double integrateSegment(double[][] rows, double[][] scratch, double[][] transformed,
            double length, boolean dynamicallyAdjust, double maxDt, boolean lowRes, boolean force,
            QuaSSENativeIntegrator owner, double samplingRate, double[] spectrumCopy, Rates rates) {
        if (length == 0) return 0;
        double intervals = dynamicallyAdjust ? Math.ceil(length / maxDt) : Math.floor(length / maxDt);
        double dt = dynamicallyAdjust ? length / intervals : maxDt;
        // Compatibility: legacy fixed-dt mode drops the remainder. Sampling inputs require dynDt=true;
        // repairing the old mode's timestep convention is a separate numerical change.
        double[] spectrum = lowRes ? fftFYLo : fftFYHi;
        if (spectrumCopy == null) {
            populatefY(dt, force, true, lowRes, false);
        } else {
            // All workers use the same kernel builder. Capture its spectrum before another
            // segment changes the time step; the expensive integration runs outside the lock.
            synchronized (traversal) {
                populatefY(dt, force, true, lowRes, false);
                System.arraycopy(spectrum, 0, spectrumCopy, 0, spectrum.length);
            }
            spectrum = spectrumCopy;
        }
        boolean scaleD = rows.length == 2; // Branch likelihood has E and D; fossil-sampling probabilities have only E.
        if (owner != null && Double.isFinite(intervals) && intervals >= 0
                && intervals <= Integer.MAX_VALUE && intervals == Math.rint(intervals)) {
            return integrateNativeSegment(rows, owner, dt, (int) intervals, lowRes, samplingRate, spectrum, rates, scaleD);
        } else {
            // Compatibility: preserve the existing int-loop limitation outside JNI's step-count range.
            double[] birth = lowRes ? rates.birthLo : rates.birthHi;
            double[] death = lowRes ? rates.deathLo : rates.deathHi;
            double maxRateSum = SSEUtils.maxRateSum(birth, death, samplingRate, birth.length, false);
            double maxGrowingSum = maxRateSum * (dt / 2) > SSEUtils.REACTION_HEADROOM
                    ? SSEUtils.maxRateSum(birth, death, samplingRate, birth.length, true) : 0;
            double logScale = 0;
            for (int i = 0; i < intervals; ++i)
                logScale += integrateStep(rows, scratch, transformed, dt, lowRes, owner, samplingRate,
                        spectrum, rates, scaleD, maxRateSum, maxGrowingSum);
            return logScale;
        }
    }

    @Override
    protected double normalizeDs(int nodeIdx, boolean lowRes, boolean jtransforms) {
        double dx;
        double[] dsAtNode;
        if (lowRes) {
            dsAtNode = esDsLo[nodeIdx][1];
            dx = dXbin;
        } else {
            dsAtNode = esDsHi[nodeIdx][1];
            dx = dXbin / hiLoRatio;
        }

        double normalizationFactorFromDs = jtransforms
                ? SSEUtils.calculateNormalizationFactorJTransforms(dsAtNode, dx)
                : SSEUtils.calculateNormalizationFactor(dsAtNode, dx);
        if (!(normalizationFactorFromDs > 0) || !Double.isFinite(normalizationFactorFromDs))
            throw new ArithmeticException("Invalid D normalization at node " + nodeIdx
                    + " on the " + (lowRes ? "coarse" : "fine") + " grid.");
        if (!jtransforms) {

            // debugging
            // System.out.println("D's prior to normalization inside normalizeDs = " + Arrays.toString(dsAtNode));

            for (int i=0; i < dsAtNode.length; i += 2) {
                dsAtNode[i] /= normalizationFactorFromDs;
            }
        } else {

            // debugging
            // System.out.println("D's prior to normalization inside normalizeDs = " + Arrays.toString(dsAtNode));

            // just first half (real part)
            for (int i=0; i < (dsAtNode.length/2); i++) {
                dsAtNode[i] /= normalizationFactorFromDs;
                // there will be an additional step of normalization when in option 3
                // as a result of integrating the tip-end part in high-res
            }
        }

        // debugging
        // System.out.println("    normalization factor inside normalizeDs, for node " + nodeIdx + " = " + normalizationFactorFromDs);
        // System.out.println("    log-normalization factor inside normalizeDs, for node " + nodeIdx + " = " + Math.log(normalizationFactorFromDs));

        return Math.log(normalizationFactorFromDs); // the equivalent of ans[[1]] in diversitree (or ans.hi[[1]])
    }

    @Override
    protected void mergeChildrenNodes(Node aNode, boolean jtransforms) {
        int nodeIdx = aNode.getNr();
        double nodeHeight = aNode.getHeight();

        List<Node> childrenNode = aNode.getChildren();
        Node leftChild = childrenNode.get(0);
        int leftChildIdx = leftChild.getNr();
        Node rightChild = childrenNode.get(1);
        int rightChildIdx = rightChild.getNr();

        double[][][] esDs;
        double[] birthRatesAtRightRes;
        int nUsefulXbinAtRightRes;
        if (nodeHeight < tc) {
            esDs = esDsHi;
            nUsefulXbinAtRightRes = nUsefulXbinsHi;
            birthRatesAtRightRes = ratesAt(nodeIdx).birthHi;
        } else {
            esDs = esDsLo;
            nUsefulXbinAtRightRes = nUsefulXbinsLo;
            birthRatesAtRightRes = ratesAt(nodeIdx).birthLo;
        }

        // debugging
        // System.out.println("\nMerging children");
        // System.out.println("E's before merging = " + Arrays.toString(esDs[leftChildIdx][0]));
        // System.out.println("D's left before merging = " + Arrays.toString(esDs[leftChildIdx][1]));
        // System.out.println("D's right before merging = " + Arrays.toString(esDs[rightChildIdx][1]));
        // System.out.println("Birth rates = " + Arrays.toString(birthRatesAtRightRes));

        // The birth belongs to the parent lineage. At a shift, the background sister supplies
        // E for continuing into the past; both daughter D values retain their own history.
        int eChild = leftChild == focalStem ? rightChildIdx : leftChildIdx;
        // proper merging
        for (int i=0, j=0; i<(esDs[nodeIdx][0].length/2); ++i, j+=2) {
            if (i < nUsefulXbinAtRightRes) {
                if (jtransforms) {
                    esDs[nodeIdx][0][i] = esDs[eChild][0][i]; // E's
                    esDs[nodeIdx][1][i] = esDs[leftChildIdx][1][i] * esDs[rightChildIdx][1][i] * birthRatesAtRightRes[i]; // D's
                } else {
                    esDs[nodeIdx][0][j] = esDs[eChild][0][j]; // E's
                    esDs[nodeIdx][1][j] = esDs[leftChildIdx][1][j] * esDs[rightChildIdx][1][j] * birthRatesAtRightRes[i]; // D's
                }
            }
            // beyond useful continuous trait bins
            else {
                if (jtransforms) {
                    esDs[nodeIdx][0][i] = 0.0; // rest is 0's
                    esDs[nodeIdx][1][i] = 0.0;
                } else {
                    esDs[nodeIdx][0][j] = 0.0; // rest is 0's
                    esDs[nodeIdx][1][j] = 0.0;
                }
            }
        }
    }

    /*
     * Math-y methods start below
     */
    @Override
    public void populatefY(double aDt, boolean forceRecalcKernel, boolean doFFT, boolean lowRes, boolean jtransforms) {
        super.populatefY(aDt, forceRecalcKernel, doFFT, lowRes, jtransforms);
    }

    @Override
    public void populatePriorProbAtRoot(double[] dsAtRoot, double dxAtRightRes, int nXBinsAtRightRes, int nUsefulXBinsAtRightRes, String aRootPriorType, boolean jtransforms) {
        // making sure things have the right dimensions (dividing dsAtRoot by two because it carries real and imaginary parts)
        if (providedPriorAtRoot && got2LowRes && ((priorProbsAtRoot.length / hiLoRatio) != nUsefulXbinsLo))
            throw new RuntimeException("ERROR: You need to specify " + nUsefulXbinsHi + " prior probability values, but you specified " + priorProbsAtRoot.length + ". Exiting...");
        else if (providedPriorAtRoot && !got2LowRes && (priorProbsAtRoot.length != nUsefulXbinsHi)) {
            throw new RuntimeException("ERROR: The number of prior probabilities did not match the number of discrete quantitative bins at high resolution. Exiting...");
        }

        // now we populate prior probs
        if (aRootPriorType.equals(FLAT)) {
            for (int i=0; i<nUsefulXBinsAtRightRes; ++i) {
                priorProbsAtRoot[i] = 1.0 / ((nXBinsAtRightRes - 1) * dxAtRightRes);
            }
        }

        else if (aRootPriorType.equals(OBS)) {
            double sumOfDsAtRoot = 0.0;
            for (int i=0, j=0; i<nXBinsAtRightRes; ++i, j+=2) {
                if (jtransforms) sumOfDsAtRoot += dsAtRoot[i];
                else sumOfDsAtRoot += dsAtRoot[j];
            }

            // debugging
            // System.out.println("priorProbsAtRoot.length = " + priorProbsAtRoot.length);
            // System.out.println("sumOfDsAtRoot = " + sumOfDsAtRoot);
            // System.out.println("dxAtRightRes = " + dxAtRightRes);

            for (int i=0, j=0; i<nUsefulXBinsAtRightRes; ++i, j+=2) {
                if (jtransforms) priorProbsAtRoot[i] = dsAtRoot[i] / (sumOfDsAtRoot * dxAtRightRes);
                else priorProbsAtRoot[i] = dsAtRoot[j] / (sumOfDsAtRoot * dxAtRightRes);
            }
        }

        else { throw new RuntimeException("ERROR: You specified an invalid prior probability distribution for the root. Exiting..."); }
    }

    public void populatePriorProbAtRootJTransforms(double[] dsAtRoot, double dxAtRightRes, int nXBinsAtRightRes, int nUsefulXBinsAtRightRes, String aRootPriorType) {
        // making sure things have the right dimensions (dividing dsAtRoot by two because it carries real and imaginary parts)
        if (providedPriorAtRoot && got2LowRes && ((priorProbsAtRoot.length / hiLoRatio) != nUsefulXbinsLo))
            throw new RuntimeException("ERROR: You need to specify " + nUsefulXbinsHi + " prior probability values, but you specified " + priorProbsAtRoot.length + ". Exiting...");
        else if (providedPriorAtRoot && !got2LowRes && (priorProbsAtRoot.length != nUsefulXbinsHi)) {
            throw new RuntimeException("ERROR: The number of prior probabilities did not match the number of discrete quantitative bins at high resolution. Exiting...");
        }

        // now we populate prior probs
        if (aRootPriorType.equals(FLAT)) {
            for (int i=0; i<nUsefulXBinsAtRightRes; ++i) {
                priorProbsAtRoot[i] = 1.0 / ((nXBinsAtRightRes - 1) * dxAtRightRes);
            }
        }
        else if (aRootPriorType.equals(OBS)) {
            double sumOfDsAtRoot = 0.0;
            for (int i=0; i<nXBinsAtRightRes; ++i) sumOfDsAtRoot += dsAtRoot[i];

            // debugging
            // System.out.println("priorProbsAtRoot.length = " + priorProbsAtRoot.length);
            // System.out.println("sumOfDsAtRoot = " + sumOfDsAtRoot);
            // System.out.println("dxAtRightRes = " + dxAtRightRes);

            for (int i=0; i<nUsefulXBinsAtRightRes; ++i) {
                priorProbsAtRoot[i] = dsAtRoot[i] / (sumOfDsAtRoot * dxAtRightRes);
            }
        }
        else { throw new RuntimeException("ERROR: You specified an invalid prior probability distribution for the root. Exiting..."); }
    }

    // Copy current inputs into the supplied native owner; owners cache storage, not model state.
    private double integrateNativeSegment(double[][] rows, QuaSSENativeIntegrator owner,
            double dt, int steps, boolean lowRes, double samplingRate, double[] spectrum, Rates rates, boolean scaleD) {
        int[] flanks = lowRes ? nLeftNRightFlanksLo : nLeftNRightFlanksHi;
        return owner.integrateSegment(rows, lowRes ? rates.birthLo : rates.birthHi,
                lowRes ? rates.deathLo : rates.deathHi, spectrum,
                samplingRate, dt, steps, flanks[0], flanks[1], scaleD);
    }

    // Single-step entry point retained for callers using node storage and a prepared full-dt kernel.
    @Override
    protected void doIntegrateInPlace(int nodeIdx, double dt, boolean lowRes) {
        integrateStep((lowRes ? esDsLo : esDsHi)[nodeIdx], (lowRes ? scratchLo : scratchHi)[nodeIdx],
                (lowRes ? fftBufferEsDsLo : fftBufferEsDsHi)[nodeIdx], dt, lowRes, lowRes ? nativeLo : nativeHi,
                fossilSamplingRate, lowRes ? fftFYLo : fftFYHi, ratesAt(nodeIdx), false, 0, 0);
    }

    // Strang splitting: reaction half-steps surround transport with the prepared full-dt kernel.
    private double integrateStep(double[][] rows, double[][] scratch, double[][] transformed,
            double dt, boolean lowRes, QuaSSENativeIntegrator owner, double samplingRate, double[] spectrum,
            Rates rates, boolean scaleD, double maxRateSum, double maxGrowingSum) {
        if (owner != null) {
            return integrateNativeSegment(rows, owner, dt, 1, lowRes, samplingRate, spectrum, rates, scaleD);
        }
        double logScale = propagateReaction(rows, scratch, dt / 2, lowRes, false, samplingRate, rates,
                scaleD, maxRateSum, maxGrowingSum);
        propagateXInPlace(rows, transformed, scratch, lowRes);
        // E and D are real. An imaginary FFT residual escapes the reaction's attenuation
        // and can leak back into a much smaller real likelihood at the next transform.
        for (double[] row : rows)
            for (int i = 1; i < row.length; i += 2) row[i] = 0;
        return logScale + propagateReaction(rows, scratch, dt / 2, lowRes, false, samplingRate, rates,
                scaleD, maxRateSum, maxGrowingSum);
    }

    @Override
    public void propagateTInPlace(double[][] esDsAtNode, double[][] scratchAtNode, double dt, boolean lowRes, boolean jtranforms) {
        double[] birth = lowRes ? global.birthLo : global.birthHi;
        double[] death = lowRes ? global.deathLo : global.deathHi;
        double growing = esDsAtNode.length == 1
                ? SSEUtils.maxRateSum(birth, death, fossilSamplingRate, birth.length, true) : 0;
        propagateReaction(esDsAtNode, scratchAtNode, dt, lowRes, jtranforms, fossilSamplingRate, global, false, 0, growing);
    }

    // Pass the rate explicitly so Q propagation cannot mutate the data-likelihood model.
    private double propagateReaction(double[][] esDsAtNode, double[][] scratchAtNode, double dt,
            boolean lowRes, boolean jtranforms, double samplingRate, Rates rates, boolean scaleD,
            double maxRateSum, double maxGrowingSum) {
        double[] birth = lowRes ? rates.birthLo : rates.birthHi;
        double[] death = lowRes ? rates.deathLo : rates.deathHi;
        return SSEUtils.propagateReaction(esDsAtNode, scratchAtNode, birth, death, samplingRate, dt,
                birth.length, esDsAtNode.length - 1, jtranforms ? 1 : 2, scaleD, maxRateSum, maxGrowingSum);
    }

    // JTransforms version
//    @Override
//    public void propagateXInPlace(int nodeIdx, double[][] esDsAtNode, double[][] scratchAtNode, boolean lowRes) {
//
//        // debugging
//        // System.out.println("esDsAtNode[1] = " + Arrays.toString(esDsAtNode[1]));
//        // System.out.println("scratch[1] = " + Arrays.toString(scratch[1]));
//
//        // grab dt and nDimensions from state
//        if (lowRes) SSEUtils.propagateEandDinXQuaLike(esDsAtNode, scratchAtNode, fYLo, nXbinsLo, nLeftNRightFlanksLo[0], nLeftNRightFlanksLo[1], 1, esDsAtNode.length - 1, fftForEandDLo);
//        else SSEUtils.propagateEandDinXQuaLike(esDsAtNode, scratchAtNode, fYHi, nXbinsHi, nLeftNRightFlanksHi[0], nLeftNRightFlanksHi[1], 1, esDsAtNode.length - 1, fftForEandDHi);
//    }

    @Override
    public void propagateXInPlace(double[][] esDsAtNode, double[][] fftBufferEsDsAtNode, double[][] scratchAtNode, boolean lowRes) {

        QuaSSENativeIntegrator nativeX = esDsAtNode.length == nDimensions ? (lowRes ? nativeLo : nativeHi) : null;
        if (nativeX != null) {
            int[] flanks = lowRes ? nLeftNRightFlanksLo : nLeftNRightFlanksHi;
            nativeX.propagateX(esDsAtNode, lowRes ? fftFYLo : fftFYHi, flanks[0], flanks[1]);
            return;
        }

        // debugging
        // System.out.println("esDsAtNode[1] = " + Arrays.toString(esDsAtNode[1]));
        // System.out.println("scratch[1] = " + Arrays.toString(scratch[1]));

        // Use the same resolution's prepared transform for E/D as for its Gaussian kernel.
        if (lowRes) {
            SSEUtils.propagateEandDinXQuaSSE(esDsAtNode, fftBufferEsDsAtNode, fftFYLo, scratchAtNode,
                    nXbinsLo, nLeftNRightFlanksLo[0], nLeftNRightFlanksLo[1], 1, esDsAtNode.length - 1, fftLo);
        }
        else {
            SSEUtils.propagateEandDinXQuaSSE(esDsAtNode, fftBufferEsDsAtNode, fftFYHi, scratchAtNode,
                    nXbinsHi, nLeftNRightFlanksHi[0], nLeftNRightFlanksHi[1], 1, esDsAtNode.length - 1, fftHi);
        }
    }

    public void propagateXInPlaceJTransforms(double[][] esDsAtNode, double[][] scratchAtNode, boolean lowRes) {

        // debugging
        // System.out.println("esDsAtNode[1] = " + Arrays.toString(esDsAtNode[1]));
        // System.out.println("scratch[1] = " + Arrays.toString(scratch[1]));

        // grab dt and nDimensions from state
        if (lowRes) SSEUtils.propagateEandDinXQuaLike(esDsAtNode, scratchAtNode, fYLo, nXbinsLo, nLeftNRightFlanksLo[0], nLeftNRightFlanksLo[1], nDimensionsE, nDimensionsD, fftForEandDLo);
        else SSEUtils.propagateEandDinXQuaLike(esDsAtNode, scratchAtNode, fYHi, nXbinsHi, nLeftNRightFlanksHi[0], nLeftNRightFlanksHi[1], nDimensionsE, nDimensionsD, fftForEandDHi);
    }

    @Override
    public double getLogPFromRelevantObjects(double[][] esDsAtRoot, double sumOfLogNormalizationFactors, double[] birthRates, double dXAtRightRes, boolean jtransforms) {
        if (!conditionOnRoot || !conditionOnSampling || (focalStem != null && focalStem.getParent().isRoot()))
            return conditionedLogP(esDsAtRoot, sumOfLogNormalizationFactors, birthRates,
                    dXAtRightRes, jtransforms);
        double[] esAtRoot = esDsAtRoot[0];
        double[] dsAtRoot = esDsAtRoot[1];

        // debugging
        // System.out.println("\nProcessing quantitites at root");
        // System.out.println("priorProbsAtRoot = " + Arrays.toString(priorProbsAtRoot));
        // System.out.println("esAtRoot = " + Arrays.toString(esAtRoot));
        // System.out.println("dsAtRoot = " + Arrays.toString(dsAtRoot));
        // System.out.println("esAtRoot.length = " + dsAtRoot.length);
        // System.out.println("priorProbsAtRoot.length = " + priorProbsAtRoot.length);
        // System.out.println("birthRates = " + Arrays.toString(birthRates));
        // System.out.println("birthRates.length = " + birthRates.length);

        // conditioning on survival of lineages
        double denomSumForConditioning = 0.0;

        /*
         * priorProbsAtRoot.length should be = nUsefulXBins at the right resolution
         * unlike the esDs array, we do not interdigitate values, which is why we
         * index priorProbsAtRoot with 'i', but index 'esAtRoot' and 'dsAtRoot'
         * below with 'j'
         */
        for (int i=0, j=0; i<priorProbsAtRoot.length; ++i, j+=2) {
            if (jtransforms) denomSumForConditioning += (priorProbsAtRoot[i] * birthRates[i] * Math.pow(1 - esAtRoot[i], 2));
            else denomSumForConditioning += (priorProbsAtRoot[i] * birthRates[i] * Math.pow(1 - esAtRoot[j], 2));
        }

        // Root-prior values are densities: the conditioning integral is the sum times dx.
        // Integrate before dividing D; multiplying D by dx afterwards adds an erroneous dx^2.
        denomSumForConditioning *= dXAtRightRes;
        if (!(denomSumForConditioning > 0) || !Double.isFinite(denomSumForConditioning))
            throw new ArithmeticException("Invalid root-conditioning integral on the "
                    + (got2LowRes ? "coarse" : "fine") + " grid.");
        for (int i=0, j=0; i<priorProbsAtRoot.length; ++i, j+=2) {
            if (jtransforms) dsAtRoot[i] /= denomSumForConditioning;
            else dsAtRoot[j] /= denomSumForConditioning;
        }

        // debugging
        // System.out.println("Denominator sum = " + denomSumForConditioning);
        // System.out.println("dsAtRoot after conditioning on survival = " + Arrays.toString(dsAtRoot));

        // incorporating prior probabilities at root
        double prodSumPriorDs = 0.0;
        for (int i=0, j=0; i<priorProbsAtRoot.length; ++i, j+=2) {
            if (jtransforms) prodSumPriorDs += (priorProbsAtRoot[i] * dsAtRoot[i]);
            else prodSumPriorDs += (priorProbsAtRoot[i] * dsAtRoot[j]);
        }

        // Branch normalization cannot catch disjoint underflowed root partials: validate the
        // final product integral too, rather than reporting numerical loss as zero model support.
        if (!(prodSumPriorDs > 0) || !Double.isFinite(prodSumPriorDs))
            throw new ArithmeticException("Invalid root likelihood integral on the "
                    + (got2LowRes ? "coarse" : "fine") + " grid.");

        double thisLogLik = Math.log(prodSumPriorDs * dXAtRightRes) + sumOfLogNormalizationFactors; // denormalizing by adding sumOfLogNormalizationFactors

        return thisLogLik;
    }

    // Integrate first, then condition: averaging pointwise ratios would change the trait model.
    // Root mode retains the starting birth-density factor; origin mode has no event at its start.
    private double conditionedLogP(double[][] rows, double scales, double[] birthRates,
            double dx, boolean jtransforms) {
        double[] failure = conditionOnRhoSampling ? probabilityAtAge(startingAge, 0, global) : rows[0];
        double[] otherFailure = failure;
        // Given the shared trait, daughter successes are independent in their respective regimes.
        // The merged E is global. Q reuses a single workspace, so save global Q before evaluating focal Q.
        if (conditionOnRoot && focalStem != null && focalStem.getParent().isRoot()) {
            if (conditionOnRhoSampling) {
                failure = failure.clone();
                otherFailure = probabilityAtAge(startingAge, 0, focal);
            } else if (conditionOnSampling) {
                otherFailure = (got2LowRes ? esDsLo : esDsHi)[focalStem.getNr()][0];
            }
        }
        double numerator = 0, denominator = 0;
        for (int i = 0; i < priorProbsAtRoot.length; ++i) {
            int j = jtransforms ? i : 2 * i;
            // Probability workspaces use interleaved storage even for legacy packed-row callers.
            int probabilityIndex = conditionOnRhoSampling ? 2 * i : j;
            double success = conditionOnSampling || conditionOnRhoSampling ? 1 - failure[probabilityIndex] : 1;
            numerator += priorProbsAtRoot[i] * rows[1][j];
            double daughterSuccess = success;
            if (conditionOnRoot && otherFailure != failure) daughterSuccess = 1 - otherFailure[probabilityIndex];
            denominator += priorProbsAtRoot[i] * (conditionOnRoot ? birthRates[i] * success * daughterSuccess : success);
        }
        numerator *= dx;
        if (startTraitDistributionInput.get() != null) {
            // Weights are pi/exp(m); restore m before adding unscaled prior-tail masses.
            // In conditioned ratios the interior scales cancel only after including the tails.
            double logDenominator = 0;
            if (conditionOnSampling || conditionOnRhoSampling) {
                int last = priorProbsAtRoot.length - 1;
                int stride = conditionOnRhoSampling || !jtransforms ? 2 : 1;
                logDenominator = startTraitLogScale + Math.log(denominator * dx);
                logDenominator = logAdd(logDenominator,
                        Math.log(startTraitLeftMass) + Math.log1p(-failure[0]));
                logDenominator = logAdd(logDenominator,
                        Math.log(startTraitRightMass) + Math.log1p(-failure[stride * last]));
            }
            if (!(numerator > 0) || !Double.isFinite(numerator) || !Double.isFinite(logDenominator))
                throw new ArithmeticException("Invalid starting likelihood or conditioning integral.");
            return scales + startTraitLogScale + Math.log(numerator) - logDenominator;
        }
        denominator = !conditionOnRoot && !conditionOnSampling && !conditionOnRhoSampling ? 1 : denominator * dx;
        if (!(numerator > 0) || !Double.isFinite(numerator)
                || !(denominator > 0) || !Double.isFinite(denominator))
            throw new ArithmeticException("Invalid starting likelihood or conditioning integral.");
        return Math.log(numerator) - Math.log(denominator) + scales;
    }

    // A zero curve only rules out events assigned to that regime: an ordinary birth, or
    // an unobserved fossil continuation that must die because all living lineages are sampled.
    private boolean hasImpossibleEvent(Rates rates) {
        boolean noBirth = hasBifurcations && Arrays.stream(rates.birthLo).allMatch(x -> x == 0)
                && Arrays.stream(rates.birthHi).allMatch(x -> x == 0);
        boolean noDeath = hasTerminalFossils && presentSamplingProbability == 1
                && Arrays.stream(rates.deathLo).allMatch(x -> x == 0) && Arrays.stream(rates.deathHi).allMatch(x -> x == 0);
        if (!noBirth && !noDeath) return false;
        if (focalStem == null) return true;
        for (Node node : tree.getNodesAsArray()) {
            if (ratesAt(node.getNr()) != rates) continue;
            if (noBirth && !node.isLeaf() && !node.isFake()) return true;
            if (noDeath && node.isLeaf() && node.getHeight() > 0 && !node.isDirectAncestor()) return true;
        }
        return false;
    }

    @Override
    public synchronized double calculateLogP() {

        tree = treeInput.get();
        if (!refreshSamplingParameters() || !refreshStartingAge())
            return logP = Double.NEGATIVE_INFINITY;
        try {
            validateObservations(tree);
            validateSamplingTree();
        } catch (IllegalArgumentException invalidTree) {
            return logP = Double.NEGATIVE_INFINITY;
        }
        if (!locateSubtree() || !refreshGrid()) return logP = Double.NEGATIVE_INFINITY;
        if ((hasFossils && fossilSamplingRate == 0) || presentSamplingProbability == 0)
            return logP = Double.NEGATIVE_INFINITY;

        // refreshing parameters
        populateMacroevolParams();

        // Identifiable mathematical zeros precede any observation/product normalization.
        // An origin tree with only ancestral samples needs no birth; fake nodes are observations.
        if (hasImpossibleEvent(global) || (focalStem != null && hasImpossibleEvent(focal)))
            return logP = Double.NEGATIVE_INFINITY;

        // refreshing tree and root
        tree = treeInput.get();
        Node rootNode = tree.getRoot();
        int rootIdx = rootNode.getNr();
        
        q2d.refreshParams();
        try {
            if (!hasFossils && !rootNode.isLeaf()
                    // Custom observation subclasses can depend on inputs absent from the cache key.
                    && (q2d.getClass() == GaussianTipObservationModel.class
                    || q2d.getClass() == NormalCenteredAtObservedLinkFn.class)) {
                GaussianTipObservationModel normal = (GaussianTipObservationModel) q2d;
                double sd = normal.sdNormalQuTrValueInput.get().getArrayValue();
                refreshBranchModels(sd);
                if (traversal == null) initializeTraversal();
                traversal.run(tree, (node, childChanged) -> prepareBranch(node, normal, childChanged));
                prepareWrite(rootIdx);
                mergeChildrenNodes(rootNode, false);
                finishRoot(rootNode, false, false);
            } else {
                for (int i = 0; i < branches.length; i++) prepareWrite(i);
                populateTipsEsDs(nDimensions, nXbinsHi, true, false);
                initializeSampleEvents();
                startRecursionAtRootNode(rootNode, false, false);
            }
        } catch (RuntimeException | Error failure) {
            // A completed child may already have replaced its rows while an ancestor still
            // has its old key. Force a full visit on retry; store/restore protects accepted keys.
            Arrays.fill(branches, null);
            model = null;
            throw failure;
        }

        // debugging
        // System.out.println("Log-normalization factors = " + Arrays.toString(logNormalizationFactors));

        // put it all together
        double sumOfLogNormalizationFactors = 0.0;
        for (double d: logNormalizationFactors) sumOfLogNormalizationFactors += d;
        double[][] esDsAtRootAtRightRes;
        double[] birthRatesAtRightRes;
        double dxAtRightRes;
        if (got2LowRes) {
            esDsAtRootAtRightRes = esDsLo[rootIdx]; // low res
            birthRatesAtRightRes = global.birthLo;
            dxAtRightRes = dXbin;
        }
        else {
            esDsAtRootAtRightRes = esDsHi[rootIdx]; // high res
            birthRatesAtRightRes = global.birthHi;
            dxAtRightRes = dXbin / hiLoRatio;
        }

        // debugging
        // System.out.println("logNormalizationFactors = " + Arrays.toString(logNormalizationFactors));

        // apply prior within
        // Distribution owns the scalar snapshot used by CompoundDistribution and BEAST rejection.
        logP = getLogPFromRelevantObjects(esDsAtRootAtRightRes, sumOfLogNormalizationFactors, birthRatesAtRightRes, dxAtRightRes, false);

        return logP;
    }

    // Allocate the traversal on first use. Only native parallel execution needs additional workspaces.
    private void initializeTraversal() {
        try {
            if (branchWorkers > 1) {
                workspaces = new Workspace[branchWorkers];
                for (int i = 0; i < branchWorkers; i++)
                    workspaces[i] = new Workspace(nXbinsLo, nXbinsHi, nDimensionsE + nDimensionsD);
            }
            traversal = new QuaSSEBranchTraversal(branchWorkers);
        } catch (RuntimeException | Error failure) {
            closeWorkers();
            throw failure;
        }
    }

    // Invalidate keys in the regime whose numerical inputs changed. The traversal propagates
    // misses to ancestors; the branch key itself detects a change of regime on a proposed tree.
    private void refreshBranchModels(double sd) {
        boolean backgroundChanged = model == null || !model.matches(sd, global);
        boolean focalChanged = focalStem != null && (focalModel == null || !focalModel.matches(sd, focal));
        if (!backgroundChanged && !focalChanged) return;
        for (int i = 0; i < branches.length; i++)
            if (branches[i] != null && (branches[i].focal() ? focalChanged : backgroundChanged)) branches[i] = null;
        if (backgroundChanged) model = new BranchModel(sd, global);
        if (focalChanged) focalModel = new BranchModel(sd, focal);
    }

    // The caller protects accepted rows before dispatch. A hit leaves both rows and scale intact.
    private IntConsumer prepareBranch(Node node, GaussianTipObservationModel normal, boolean childChanged) {
        int i = node.getNr();
        Branch key = branchKey(node, normal);
        // BEAST dirties the tree and its nodes for a full posterior check. A fixed tree can
        // retain node flags from parsing. Ignore those, and flags already handled in this proposal.
        boolean dirty = tree.somethingIsDirty() && node.isDirty() != Tree.IS_CLEAN
                && (storedBranches == null || branches[i] == storedBranches[i]);
        if (!childChanged && !dirty && key.equals(branches[i])) return null;
        prepareEndpoint(node);
        // Publish the key only after this endpoint has been integrated successfully.
        return slot -> {
            processInterval(i, key.start(), key.end(), false, false, workspaces == null ? null : workspaces[slot]);
            branches[i] = key;
        };
    }

    // Record endpoint geometry, child order and the observation used by the branch cache.
    private Branch branchKey(Node node, GaussianTipObservationModel normal) {
        boolean tip = node.isLeaf();
        return new Branch(node.getParent().getNr(), tip ? -1 : node.getLeft().getNr(),
                tip ? -1 : node.getRight().getNr(), node.getHeight(), node.getParent().getHeight(),
                tip ? node.getID() : null, tip ? normal.observationFor(node.getID()) : null, ratesAt(node.getNr()) == focal);
    }

    // Start an ordinary branch from its tip density or its two completed child rows.
    private void prepareEndpoint(Node node) {
        int i = node.getNr();
        prepareWrite(i);
        if (node.isLeaf()) {
            populateTip(node, nDimensions, true, false);
            logNormalizationFactors[i] = Math.log(presentSamplingProbability);
        } else {
            mergeChildrenNodes(node, false);
        }
    }

    // Reconcile the live grid with current parameters, including clean values restored after rejection.
    // Validate before touching any live arrays; invalid proposals leave the last usable grid intact.
    private boolean refreshGrid() {
        if (dynamicDtInput.get().getValue() != dynamicallyAdjustDt)
            throw new IllegalArgumentException("QuaSSE dynDt must remain fixed after initialization.");
        double[] previousX = xLo;
        if (!refreshGridGeometry()) return false;
        if (previousX != xLo) {
            priorProbsAtRoot = null;
        }
        return true;
    }


    /*
     * Getters and setters
     */
    public double[] getLambda(boolean lowRes) {
        if (lowRes) return global.birthLo;
        else return global.birthHi;
    }

    public double[] getMu(boolean lowRes) {
        if (lowRes) return global.deathLo;
        else return global.deathHi;
    }

    public double[] getfY(boolean lowRes) {
        if (lowRes) return fYLo;
        else return fYHi;
    }

    public double[] getfftFY(boolean lowRes) {
        if (lowRes) return fftFYLo;
        else return fftFYHi;
    }

    double[][][] getEsDs(boolean lowRes) {
        if (lowRes) return esDsLo;
        else return esDsHi;
    }

    public double[][][] getScratch(boolean lowRes) {
        if (lowRes) return scratchLo;
        else return scratchHi;
    }

    double[][] getEsDsAtNode(int nodeIdx, boolean lowRes) {
        if (lowRes) return esDsLo[nodeIdx];
        return esDsHi[nodeIdx];
    }

    public double[][] getScratchAtNode(int nodeIdx, boolean lowRes) {
        if (lowRes) return scratchLo[nodeIdx];
        else return scratchHi[nodeIdx];
    }

    public int getNUsefulTraitBins(boolean lowRes) {
        if (lowRes) return nUsefulXbinsLo;
        else return nUsefulXbinsHi;
    }

    // for debugging
    public void setGot2LowRes() {
        got2LowRes = true;
    }

    @Override
    public List<String> getArguments() {
        return null;
    }

    @Override
    public List<String> getConditions() {
        return null;
    }

    @Override
    public void sample(State state, Random random) {

    }
}
