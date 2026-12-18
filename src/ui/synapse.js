// Synapse Workshop — visual interface for Expert mode
// Renders the two coding ends as nucleotide strips facing each other,
// modelled on the RAG1/2 synaptic complex (paired-end complex).
// Pure rendering: reads state from parameters, writes to DOM.

import { escHTML, comp } from '../biology/core.js';
import { strandGaps, ohLen, endGeometry } from '../biology/engine.js';

const SRC_COLORS = { V:'bV', D:'bD', J:'bJ', P:'bP', N:'bN', C:'bC', F:'bF' };
const MAX_BASES_SHOWN = 10; // bases from each end shown in the diagram

/**
 * Render a row of nucleotide blocks (the coding-strand 5'→3' view of one end).
 * For the left (right-facing) end: show the LAST N bases (junction-proximal).
 * For the right (left-facing) end: show the FIRST N bases (junction-proximal).
 * @param {Array}  arr       — array of {b, src} nucleotide objects
 * @param {string} side      — 'right' (left coding end) | 'left' (right coding end)
 * @param {number} maxBases  — maximum blocks to render
 */
function ntStrip(arr, side, maxBases = MAX_BASES_SHOWN) {
  if (!arr || !arr.length) return '<span class="synapseEllipsis">—</span>';
  let shown;
  if (side === 'right') {
    // Left coding end: show last maxBases, with ellipsis on the left if truncated
    const start = Math.max(0, arr.length - maxBases);
    shown = arr.slice(start);
    const prefix = start > 0 ? '<span class="synapseEllipsis">…</span>' : '';
    return prefix + shown.map(n =>
      `<span class="synapseBase ${SRC_COLORS[n.src] || 'bC'}">${escHTML(n.b)}</span>`
    ).join('');
  } else {
    // Right coding end: show first maxBases, with ellipsis on the right if truncated
    shown = arr.slice(0, maxBases);
    const suffix = arr.length > maxBases ? '<span class="synapseEllipsis">…</span>' : '';
    return shown.map(n =>
      `<span class="synapseBase ${SRC_COLORS[n.src] || 'bC'}">${escHTML(n.b)}</span>`
    ).join('') + suffix;
  }
}

/**
 * Build the junction-zone icon and text based on current end state.
 */
function gapZone(Le, Re) {
  if (!Le && !Re) {
    return { icon: '🔒', iconClass: 'locked', text: 'Hairpins\nclosed', textClass: '' };
  }
  if (Le && Re) {
    const { strandGaps: sg } = { strandGaps: strandGaps };  // local alias
    const lgaps = sg(Le), rgaps = sg(Re);
    const lBlunt = lgaps.blunt, rBlunt = rgaps.blunt;
    if (lBlunt && rBlunt) {
      return { icon: '⚡', iconClass: 'ready', text: 'Ready to\nligate', textClass: 'ready' };
    }
    return { icon: '◇', iconClass: 'open', text: 'Processing\nendings', textClass: 'open' };
  }
  return { icon: '◇', iconClass: 'open', text: 'One end\nopen', textClass: 'open' };
}

/**
 * Derive the displayed nucleotide array for one coding end.
 * Uses the plus[] array (5'→3' coding-strand view) which is maintained by syncLegacyEnd.
 */
function endDisplayArr(e) {
  if (!e || !e.plus) return [];
  return e.plus;
}

/**
 * Render the 4-step progress indicator.
 * @param {number} step — 0 = Segments, 1 = Artemis, 2 = TdT/Exo, 3 = Join/Done
 */
export function renderProgress(step) {
  const steps = ['1 · Segments', '2 · Artemis', '3 · TdT / Exo', '4 · Join'];
  return '<div class="synapseProgress">' +
    steps.map((label, i) => {
      const cls = i < step ? 'done' : (i === step ? 'active' : '');
      return `<div class="synapseStep ${cls}">${label}</div>`;
    }).join('') +
    '</div>';
}

/**
 * Render the central synapse diagram.
 * Shows left coding end | junction zone | right coding end.
 */
export function renderSynapseDiagram(Le, Re, leftLabel = 'Left end', rightLabel = 'Right end') {
  const leftArr  = endDisplayArr(Le);
  const rightArr = endDisplayArr(Re);

  const leftStrip  = ntStrip(leftArr,  'right');
  const rightStrip = ntStrip(rightArr, 'left');

  const gap = gapZone(Le, Re);
  const gapHtml = `<div class="synapseJunctionZone">
    <div class="synapseGapIcon ${gap.iconClass}">${gap.icon}</div>
    <div class="synapseGapText ${gap.textClass}" style="white-space:pre;text-align:center;line-height:1.3">${gap.text}</div>
  </div>`;

  const leftPanel = `<div class="synapseEndPanel">
    <div class="synapseEndLabel">${escHTML(leftLabel)}</div>
    <div class="synapseNtRow" style="justify-content:flex-end">${leftStrip || '<span style="color:var(--dim);font-size:11px">awaiting hairpin cut</span>'}</div>
    ${Le ? `<div style="font-size:10px;color:var(--dim);margin-top:3px">${strandGaps(Le).blunt ? '— blunt —' : ohLen(Le) + ' nt overhang'}</div>` : ''}
  </div>`;

  const rightPanel = `<div class="synapseEndPanel">
    <div class="synapseEndLabel">${escHTML(rightLabel)}</div>
    <div class="synapseNtRow" style="justify-content:flex-start">${rightStrip || '<span style="color:var(--dim);font-size:11px">awaiting hairpin cut</span>'}</div>
    ${Re ? `<div style="font-size:10px;color:var(--dim);margin-top:3px">${strandGaps(Re).blunt ? '— blunt —' : ohLen(Re) + ' nt overhang'}</div>` : ''}
  </div>`;

  return `<div class="synapseDiagram">${leftPanel}${gapHtml}${rightPanel}</div>`;
}

/**
 * Derive a plain-English status message based on the current workshop state.
 * Returns { text, cls } where cls is 'ok'|'warn'|'info'.
 */
export function synapseStatus(Le, Re, mode) {
  if (!Le && !Re) return { text: 'Click a cut position on either hairpin below to open the coding end with Artemis.', cls: 'info' };
  if (Le && !Re)  return { text: 'Left hairpin opened. Now click a cut position on the right hairpin.', cls: 'info' };
  if (!Le && Re)  return { text: 'Right hairpin opened. Now click a cut position on the left hairpin.', cls: 'info' };

  // Both open
  const { canLigateHard } = await import('../biology/engine.js').catch(()=>({}));
  // synchronous version — use strandGaps directly
  const lBlunt = strandGaps(Le).blunt;
  const rBlunt = strandGaps(Re).blunt;
  const lOh = ohLen(Le), rOh = ohLen(Re);
  const lGeom = endGeometry(Le), rGeom = endGeometry(Re);

  if (lBlunt && rBlunt) {
    return { text: '⚡ Both coding ends are blunt. Ligase IV can seal the junction — click <b>Complete NHEJ joining</b>.', cls: 'ok' };
  }
  if (lGeom.kind === '3' && rGeom.kind === '3') {
    return { text: 'Both ends carry 3′ overhangs — Pol μ-like end-bridging can extend the shorter primer and create compatible overhangs for ligation.', cls: 'warn' };
  }
  if (lGeom.kind === '3' || rGeom.kind === '3') {
    const which = lGeom.kind === '3' ? 'left' : 'right';
    return { text: `The ${which} end has a 3′ overhang (TdT substrate). Optionally add N nucleotides with TdT, or trim with exonuclease, then resolve the remaining overhang.`, cls: 'warn' };
  }
  if (lGeom.kind === '5' || rGeom.kind === '5') {
    const which = lGeom.kind === '5' ? 'left' : 'right';
    return { text: `The ${which} end has a 5′ overhang. The recessed 3′ end can be extended by polymerase fill-in. TdT cannot act here.`, cls: 'warn' };
  }
  return { text: 'Processing coding ends — use TdT, exonuclease, or Pol μ-like end-bridging to reach a ligatable state.', cls: 'info' };
}

/**
 * Render the expert-mode action cards for each coding end.
 */
export function renderExpertEndCards(Le, Re, muUsed, callbacks) {
  function card(key, e, label) {
    if (!e) {
      return `<div class="expertEndCard">
        <h4>${escHTML(label)}</h4>
        <div class="hint" style="font-size:11px">Open the hairpin first.</div>
      </div>`;
    }

    const lGeom = endGeometry(e);
    const geomBadge = lGeom.kind === 'blunt'
      ? '<span class="endGeomBadge blunt">Blunt</span>'
      : lGeom.kind === '3'
        ? `<span class="endGeomBadge three">3′ overhang ${lGeom.len} nt</span>`
        : `<span class="endGeomBadge five">5′ overhang ${lGeom.len} nt</span>`;

    // TdT buttons: enabled only if free 3'-OH is available and not locked
    const { tdtAllowed, canFillCoding, canFillTemplate,
            junctionTerminalIndex, strandGaps: sg } = callbacks;
    const tdt = !muUsed && tdtAllowed(e);
    const fillC = !muUsed && canFillCoding(e);
    const fillT = !muUsed && canFillTemplate(e);
    const hasTop = junctionTerminalIndex(e, 'top') >= 0;
    const hasBot = junctionTerminalIndex(e, 'bottom') >= 0;
    const canChewC = !muUsed && hasTop;
    const canChewT = !muUsed && hasBot;

    const tdtRow = `<div class="tdtBtnRow">
      <span style="font-size:11px;color:var(--dim)">TdT:</span>
      ${['A','G','C','T'].map(b =>
        `<button ${tdt?'':'disabled'} onclick="${callbacks.addTdT}('${key}','${b}')">${b}</button>`
      ).join('')}
      ${!tdt ? '<span class="hint" style="font-size:10px">no free 3′-OH</span>' : ''}
    </div>`;

    const exoRow = `<div class="chewRow">
      <button ${canChewC?'':'disabled'} onclick="${callbacks.chewCoding}('${key}')">Exonuclease → coding strand</button>
      <button ${canChewT?'':'disabled'} onclick="${callbacks.chewTemplate}('${key}')">Exonuclease → template strand</button>
    </div>`;

    return `<div class="expertEndCard">
      <h4>${escHTML(label)} ${geomBadge}</h4>
      ${tdtRow}
      ${exoRow}
    </div>`;
  }

  const left  = card('L', Le, 'Left coding end');
  const right = card('R', Re, 'Right coding end');
  return `<div class="expertEndGrid">${left}${right}</div>`;
}
