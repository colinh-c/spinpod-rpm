# SpinPod RPM

Choose a rotation rate for passive spherical particles in a filled, horizontal rotating vessel. Enter the material and vessel, pick an objective, and set a target. The calculator returns the sampled RPM with the lowest predicted value and the RPM closest to the target. The plot and table show how much the prediction actually changes across eligible speeds.

[SpinPod RPM Guide](public/SpinPod_RPM_Guide.pdf) · [Browse the equations, workbook and verification data](research/README.md) · [Download the research archive](public/SpinPod_RPM_Data.zip)

## Try it

Open `public/index.html` in a browser. All calculations run locally. To serve it over HTTP, run `python -m http.server 8000 --directory public` from the repository root, then open [the calculator on localhost](http://localhost:8000).

The starter example uses a 2 µm sphere at 1.08 times the density of water in a 30 mm diameter, 100 mm long tube. The observation lasts 300 seconds at a starting radius of 12 mm. Across 1–20 RPM, predicted surface stress spans 0.213211–0.213214 mPa. The minimum occurs at 1 RPM. For a target of 0.25 mPa the closest speed is 20 RPM, still about 0.0368 mPa below target. Choosing particle drift instead gives a minimum displacement bound at 13 RPM. Adjacent speeds give similar results.

## Where the numbers come from

The app evaluates explicit equations for the slip-induced RMS tangential stress on a sphere, a bound on deterministic displacement in the pod frame, and centrifugal acceleration at the selected radius. Its inputs are material properties, vessel dimensions and run settings. The underlying spreadsheet and Python implementation provide reference calculations. The Fluent data check specific assumptions and magnitudes. The app performs no machine-learning training or fitting.

The analytical predictions apply after spin-up in a smooth, fully filled vessel. Brownian displacement is reported separately. Microbial swimming, startup stress histories and calibration against experimental particle tracks are outside the model. The included validation data identify the accepted time windows and the diagnostic portion of the five-minute run.

## Reproduce and deploy

Run `node --test tests/model.test.cjs` to check the published dashboard against the worked example, material choices and eligibility rules. The research directory documents how to reproduce the reference calculations.

Run `python scripts/package_data.py` after updating the research data to rebuild the downloadable ZIP. The site links to it under **How the estimate works**.

For Vercel, import this repository with the root directory set to the repository root and the framework preset set to **Other**. The static output directory is `public`. The site serves the calculator, guide and research download.
