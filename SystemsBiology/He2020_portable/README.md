# He2020 Portable v0.1.2

Computational systems biology framework for mechanistic modeling of breast cancer cell proliferation, estrogen receptor signaling, cell-cycle regulation and pharmacological responses to endocrine therapy and CDK4/6 inhibition. It integrates ODE simulation, alternative growth formulations and exploratory drug resistance modeling for research in systems pharmacology, computational oncology and mathematical biology.

**Developer and maintainer:** Anthony Peter  
Department of Chemistry, Mkwawa University College of Education (MUCE), University of Dar es Salaam (UDSM), Iringa, Tanzania.  
Email: anthony.pete@udsm.ac.tz

## Installation

```bash
python -m pip install he2020-portable
```

Alternatively, install from an extracted GitHub portable archive using `python -m pip install .`.

## Example

```python
import he2020
he2020.show()

model = he2020.load_model("original_logistic")
control = model.simulate(days=7)
treated = model.simulate(days=7, palbociclib=1)
print(control["cell"][-1], treated["cell"][-1])
```

Jupyter Notebook: run `%load_ext he2020` then `%he2020 show`. The banner uses HTML in Jupyter and plain text or terminal colors elsewhere.

## Model variants and technical details

- `original_logistic`, `recalibrated_logistic`, `gompertz`, `logistic_resistance`.
- NumPy and SciPy; BDF integrator; 59 original parameters and 14 original ODE states.
- Time is in hours and drug concentration is in micromolar. `deprivation=True` uses deposited two-phase E2.
- PyPI installs the Python API and canonical JSON model. The separate portable archive includes MATLAB scripts, parameter CSV/MAT, deposited SBML and ensemble workbook.
- MATLAB: load `parameters.mat` and use the deposited model and helper with the original protocol. SBML covers the original deposited model, not resistance or Gompertz. The ensemble workbook has 400 entries, not all unique.
- No pickle required. MATLAB variants and SBML cross-engine trajectory tests are not included in this release.

## Acknowledgements and scientific attribution

The developer gratefully acknowledges Wei He, Diane M. Demas, Isabel P. Conde, Ayesha N. Shajahan-Haq and William T. Baumann (2020), *Mathematical modelling of breast cancer cells in response to endocrine therapy and Cdk4/6 inhibition*, Journal of the Royal Society Interface, 17, 20200339, [DOI: 10.1098/rsif.2020.0339](https://doi.org/10.1098/rsif.2020.0339), for their foundational model and deposited research materials. This independent package adapts and extends those materials through a portable Python implementation, numerical simulation, alternative growth formulations and exploratory drug resistance modeling.

## License

Original contributions by Anthony Peter are MIT licensed; adapted and deposited original materials retain CC BY 4.0 attribution. See LICENSE and NOTICE.md.

## Research disclaimer

For scientific research and education only. Not clinically validated; computational predictions do not constitute clinical evidence or patient treatment recommendations. No claim of superior external prediction.
