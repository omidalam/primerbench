# primerbench

A browser-based tool for evaluating PCR primers — melting temperatures, self- and cross-dimer formation, and hairpin secondary structure. Everything runs client-side, so no sequence data ever leaves your machine.

**Live:** https://omidalam.github.io/primerbench/

## Why

Existing primer tools tend to be either heavyweight desktop software or web forms that make you re-submit for every change. primerbench is built for the common bench case: you have a candidate pair, or a stretch of template you're trying to design against, and you want immediate feedback as you adjust.

## Features

### Primer pair analysis

Paste a forward and reverse primer and get:

- Annealing / melting temperature for each primer
- Homodimer formation for each primer individually
- Heterodimer formation between the two
- Hairpin (intramolecular secondary structure) detection

### Interactive sequence scan

Paste a stretch of template DNA (50–100 bp works well) and drag a slider to select a candidate primer within it. Tm, homodimer potential, and hairpin formation recalculate live as you move or resize the selection — so you can slide along the template and watch for a window with favourable properties instead of guessing, submitting, and repeating.

### Dual-temperature dimer evaluation

Dimers are scored at standard PCR annealing conditions **and** at 68 °C. Many Taq-based protocols extend at 68 °C rather than 72 °C, and a duplex that is safely melted at the higher temperature may persist at 68 °C and compete with template binding. Checking both catches problems a single-temperature evaluation would miss.

## Usage

Open the live link — there is nothing to install. The app is fully client-side; sequences are processed in the browser and are never uploaded.

## Running locally

Requires Node.js 20 or later.

```bash
git clone git@github.com:omidalam/primerbench.git
cd primerbench
npm install
npm run dev
```

Then open the URL printed in the terminal (usually `http://localhost:5173`).

To build and preview a production bundle:

```bash
npm run build
npm run preview
```

`preview` respects the configured base path, so it reflects what will actually be served in production.


## Caveats

Thermodynamic predictions are a guide, not a guarantee. Calculated Tm values depend on the salt and primer concentrations assumed by the model, and real annealing behaviour is affected by buffer composition, polymerase, and template context. Treat the output as a way to rank candidates and flag obvious problems, then validate empirically — a gradient PCR remains the final word.

## Development note

primerbench was designed and built primarily with [Claude](https://claude.ai), Anthropic's AI assistant. The scientific requirements, the thermodynamic conditions being modelled, and the validation of the output are mine; Claude did the bulk of the implementation.

I mention this because it's relevant to how you should read the code: it was written quickly and iteratively rather than assembled from an established primer-design library. The calculations have been sanity-checked against known primers, but if you spot something off, please open an issue.

## License

MIT
