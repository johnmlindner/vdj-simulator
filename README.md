# V(D)J Recombination Simulator v3.1

Interactive simulation of V(D)J recombination for education and research.

## Development

```bash
npm install
npm run dev        # http://localhost:5173/vdj-simulator/
```

## Deploy

Push to `main` — GitHub Actions builds and deploys automatically.

## Architecture

```
src/
  data/
    germline.js       IMGT segment sequences (~250 KB, auto-generated)
    segments.js       FALLBACK, SPACER, PLAN/LINEAGE, CONSTANT, MODE_DESC
  biology/
    core.js           COMP/CODONS, translate, escHTML, storage helpers
    germline.js       loadGermline() + light-locus metadata annotation
    engine.js         Hairpin/NHEJ/assessment — the full DOM-free biology
    montecarlo.js     MC_PARAMS, stochastic primitives, simulateCell()
  ui/
    state.js          Global session state + cell/stats helpers
    render.js         DNA strip renderers, hairpin SVG, translation rows
    synapse.js        Expert-mode Synapse Workshop SVG visualiser
    app.js            App controller, event wiring, MC runner
  main.js             Entry point
  style.css           Dark-theme stylesheet
```
