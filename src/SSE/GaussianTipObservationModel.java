package SSE;

import beast.base.inference.CalculationNode;
import beast.base.core.Input;
import beast.base.core.Function;
import beast.base.inference.util.InputUtil;
import beast.base.inference.parameter.RealParameter;

import java.util.Arrays;

/*
 * Used to initialize D's when quantitative trait is observed
 */
public class GaussianTipObservationModel extends CalculationNode implements LinkFn {

    final public Input<RealParameter> quTraitsInput = new Input<>("quTraits",
            "Keyed tip measurements; NaN denotes an unmeasured trait", Input.Validate.REQUIRED);
    // final public Input<RealParameter> dtInput = new Input<>("dt", "Length of time interval over which integration is carried out.", Input.Validate.REQUIRED);
    // final public Input<RealParameter> diffusionInput = new Input<>("diffusion", "Diffusion term of quantitative trait diffusion process.", Input.Validate.REQUIRED);
    final public Input<Function> sdNormalQuTrValueInput = new Input<>("sdNormalQuTrValue", "User-specified standard deviation of normal distribution for trait values (not trait value change!).", Input.Validate.REQUIRED);

    protected RealParameter quTraits;
    private double sdNormalQuTrValue; // not a parameter in the model
    private static final String LINKFUNCTION = "normalcenteredatdata";

    @Override
    public void initAndValidate() {
        quTraits = quTraitsInput.get();
        sdNormalQuTrValue = sdNormalQuTrValueInput.get().getArrayValue();
    }

    @Override
    public boolean refreshParams() {

        boolean refreshedSomething = false;

        if (InputUtil.isDirty(quTraitsInput)) {
            quTraits = quTraitsInput.get();
            refreshedSomething = true;
        }

        // This scalar is not snapshotted; a clean restored parameter must also refresh it.
        double currentSdNormalQuTrValue = sdNormalQuTrValueInput.get().getArrayValue();
        if (sdNormalQuTrValue != currentSdNormalQuTrValue) {
            sdNormalQuTrValue = currentSdNormalQuTrValue;
            refreshedSomething = true;
        }

        return refreshedSomething;
    }

    // BEAST parses the keyed vector as doubles. Only NaN denotes an absent measurement.
    Double observationFor(String taxon) {
        Double value = quTraits.getValue(taxon);
        if (value.isInfinite())
            throw new IllegalArgumentException("Infinite trait measurement for sample " + taxon);
        return value.isNaN() ? null : value;
    }

    // Initialize the observation likelihood in the active bins of a tip's cleared row.
    @Override
    public double[] getY(double[] x, double[] y, int[] flanks, String taxon, boolean ignoreRefresh) {
        if (ignoreRefresh || refreshParams()) {
            Double measured = observationFor(taxon);
            // Integrating the Gaussian over all possible measurements gives one for every trait.
            if (measured == null) {
                Arrays.fill(y, 0, x.length, 1.0);
            } else {
                for (int i = 0; i < x.length; ++i)
                    y[i] = SSEUtils.getNormalDensity(x[i], measured, sdNormalQuTrValue);
            }
        }
        return y;
    }

    @Override
    public String getLinkFnName() {
        return LINKFUNCTION;
    }

}
