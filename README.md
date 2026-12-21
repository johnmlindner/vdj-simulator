# V(D)J Recombination Simulator v3.1

Interactive simulation of V(D)J recombination for education and research.

## Development

```bash
npm ci
npm run dev        # http://localhost:5173/vdj-simulator/
npm run build      # production build
```

## Deploy

Push to `main` — GitHub Actions builds and deploys automatically.

## Architecture

The project separates reference data, biology, and browser UI. The UI can display
and edit a simulation, but the recombination engine has no DOM dependency.

```
src/
  data/
    germline.js       Germline segment sequences
    segments.js       Locus plans, segment rules, and reference constants
  biology/
    core.js           Sequence utilities, escaping, and browser storage
    germline.js       Load reference data
    engine.js         Hairpin opening, end joining, and functionality checks
    igl.js            Lambda J-C cassette pairing and constant-region models
    light-genome.js   Per-allele kappa/lambda editing state
    segment-rules.js  Segment pairing constraints shared by UI and simulation
    montecarlo.js     Random joins and headless cell simulation
  ui/
    app.js            Interactive session state and event handling
    segment-pool.js   Available segment choices for the current session
    render.js         DNA, hairpin, translation, and constant-region views
    monte-carlo-panel.js  Monte Carlo controls, progress, and downloads
    statistics.js     Local simulation counts and saved sequences
    synapse.js        Expert-mode NHEJ visualizer
  main.js             Entry point
  style.css           Dark-theme stylesheet
```

### Biology terms used in the code

- **V, D, and J** are variable, diversity, and joining gene segments. A rearranged
  receptor uses VJ segments or VDJ segments, depending on the locus.
- **RSS** means recombination signal sequence: the DNA signal recognized during
  segment joining. The simulator checks the 12/23 pairing rule.
- **NHEJ** (non-homologous end joining) is the DNA-repair pathway modeled when
  coding ends are processed and ligated.

When changing scientific behavior, keep the algorithms in `biology/` and their
reference choices in `data/`. The `ui/` modules should pass session state into
those functions rather than maintaining a second copy of the biology. For a
change to a reference sequence or model, include its source and avoid presenting
one reference haplotype as universal.
