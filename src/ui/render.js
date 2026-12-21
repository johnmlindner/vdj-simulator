// Shared rendering utilities — DNA strips, hairpin SVG, translation rows
import { comp, escHTML, CODONS, toStr, translate } from '../biology/core.js';
import { strandGaps, ohLen, MAX_HAIRPIN_OFFSET } from '../biology/engine.js';
import { iglConstantForJ } from '../biology/igl.js';

export function renderColoredLines(arr, width=60){
  let h='';
  for(let i=0;i<arr.length;i+=width){
    h += arr.slice(i,i+width).map(n=>`<span class="b${n.src}">${n.b}</span>`).join('') + '<br>';
  }
  return h;
}
export function renderColoredText(arr, width=60){
  return renderColoredLines(arr,width).replace(/<br>$/,'');
}

/* ---------- strand rendering: two separate duplexes ---------- */
export function renderEndLegacy(e,title){
  const n=e.plus.length, oh=ohLen(e);
  let topArr=[],botArr=[],pairArr=[];
  for(let i=0;i<n;i++){
    const nt=e.plus[i];
    const isPairedPos=e.side==='right' ? (i<e.pairedLen) : (i>=n-e.pairedLen);
    const showTop=isPairedPos || e.exposedStrand==='top';
    const showBot=isPairedPos || e.exposedStrand==='bot';
    topArr.push(showTop ? `<span class="b${nt.src}">${nt.b}</span>` : ' ');
    botArr.push(showBot ? `<span class="b${nt.src}">${comp(nt.b)}</span>` : ' ');
    pairArr.push(isPairedPos ? '|' : ' ');
  }
  const lines=[];
  for(let i=0;i<n;i+=60){
    lines.push(`<div class="strand seq">5'-${topArr.slice(i,i+60).join('')}-3'</div>`+
               `<div class="pairs seq">   ${pairArr.slice(i,i+60).join('')}</div>`+
               `<div class="strand seq">3'-${botArr.slice(i,i+60).join('')}-5'</div>`);
  }
  const ohTxt=oh ? `${oh} nt single-stranded overhang on the ${e.exposedStrand==='top'?'top':'bottom'} strand` : 'blunt';
  return `<div class="endbox"><h3>${title} &mdash; ${ohTxt}</h3>${lines.join('')}</div>`;
}
export function renderEnd(e,title){
  const n=Math.max(e.top.length,e.bottom.length), g=strandGaps(e);
  const topArr=[],botArr=[],pairArr=[];
  for(let i=0;i<n;i++){
    const t=e.top[i], b=e.bottom[i];
    topArr.push(t ? `<span class="b${t.src}">${t.b}</span>` : ' ');
    botArr.push(b ? `<span class="b${b.src}">${b.b}</span>` : ' ');
    pairArr.push(t&&b ? '|' : ' ');
  }
  const lines=[];
  for(let i=0;i<n;i+=60){
    lines.push(`<div class="strand seq">5'-${topArr.slice(i,i+60).join('')}-3'</div>`+
      `<div class="pairs seq">   ${pairArr.slice(i,i+60).join('')}</div>`+
      `<div class="strand seq">3'-${botArr.slice(i,i+60).join('')}-5'</div>`);
  }
  let status='blunt';
  if(g.topMissing) status=`${g.topMissing} nt missing from coding strand (bottom strand overhang)`;
  else if(g.bottomMissing) status=`${g.bottomMissing} nt missing from template strand (top strand overhang)`;
  return `<div class="endbox"><h3>${title} &mdash; ${status}</h3>${lines.join('')}</div>`;
}

/* ---------- clickable hairpin ---------- */
export function hairpinMetrics(ntArr, side){
  const view = Math.min(ntArr.length, 12);
  const cw = 15, x0 = 14, apexPad = 26;
  const w = x0 + view * cw + apexPad + 30;
  const bx = i => side === 'right' ? x0 + i * cw : x0 + apexPad + i * cw;
  // Place the hairpin apex just beyond the terminal base boundary so the
  // curved structure reads as the continuation of the nucleotide duplex.
  // Keep a small optical gap so it does not touch/overlap the glyphs.
  const apexX = side === 'right' ? x0 + view * cw - 1 : x0 + 21;
  return {view,cw,x0,apexPad,w, bx, apexX};
}

export function tdtCutX(ntArr, side, cut){
  const m = hairpinMetrics(ntArr, side);
  if(cut === 0) return m.apexX;
  const k = Math.abs(cut);
  const idx = side === 'right' ? m.view - k - 1 : k - 1;
  return m.bx(idx) + m.cw/2;
}

export function hairpinSVG(ntArr, side, chosen, end, locked=false){
  // Guided UI: show true cut boundaries between bases, limited to +/-4 nt.
  // The apex itself is represented by the curved hairpin, rather than by an
  // additional vertical cut line beside it. Monte Carlo does not use this UI.
  const MAXC = MAX_HAIRPIN_OFFSET;
  const m = hairpinMetrics(ntArr, side);
  const {view,cw,w,bx,apexX} = m;
  const shown = side === 'right' ? ntArr.slice(-view) : ntArr.slice(0, view);
  const h = 86;
  let s = `<svg class="hp" width="${w}" height="${h}" role="img" aria-label="Coding-end hairpin; click a cut boundary between bases or the hairpin apex">`;

  // Nucleotides on the two paired strands.
  for(let i = 0; i < view; i++){
    s += `<text x="${bx(i)}" y="30" text-anchor="middle">${shown[i].b}</text>`;
    s += `<text x="${bx(i)}" y="66" text-anchor="middle">${comp(shown[i].b)}</text>`;
  }

  // The hairpin itself is the 0-nt opening target.
  const hpSelected = chosen === 0 ? ' selected' : '';
  s += `<path class="hairpinPath${hpSelected}" d="M ${apexX} 26 q ${side==='right'?18:-18} 22 0 44" fill="none" stroke-linecap="round" stroke-width="2"/>`;
  s += `<path class="hairpinHit${hpSelected}" d="M ${apexX} 26 q ${side==='right'?18:-18} 22 0 44" fill="none" stroke="transparent" stroke-width="14" stroke-linecap="round" ${locked?'':'data-action="cut-hairpin" data-end="'+end+'" data-cut="0"'} tabindex="${locked?'-1':'0'}" role="button" aria-disabled="${locked?'true':'false'}" aria-label="Open hairpin at apex (0 nucleotides)"/>`;

  // Cut markers: actual vertical lines located BETWEEN bases.  Positive and
  // negative openings are represented on opposite strands.  Only +/-4 are
  // offered in guided mode; the molecular/Monte Carlo engine is not limited.
  for(let c = -MAXC; c <= MAXC; c++){
    if(c === 0) continue;
    const k = Math.abs(c);
    if(k > view) continue;

    // c is measured from the hairpin apex. The cut is the boundary after k
    // bases, so place the vertical marker halfway between adjacent bases.
    const idx = side === 'right' ? view - k - 1 : k - 1;
    const x = bx(idx) + cw/2;
    const onTop = c > 0 ? false : true;
    const y = onTop ? 16 : 52;
    const on = chosen === c ? ' on' : '';
    s += `<g class="cut${on}${locked?' disabled':''}" ${locked?'':'data-action="cut-hairpin" data-end="'+end+'" data-cut="'+c+'"'} tabindex="${locked?'-1':'0'}" role="button" aria-disabled="${locked?'true':'false'}" aria-label="Open hairpin ${c>0?'+':''}${c} nucleotides from apex"><rect x="${x-6}" y="${y-8}" width="12" height="20"/>`+
         `<line x1="${x}" y1="${y-6}" x2="${x}" y2="${y+14}"/></g>`;
  }
  s += `</svg>`;
  return s;
}

export function wrap60(s, w=60){
  if(!s) return '';
  const out = [];
  for(let i = 0; i < s.length; i += w) out.push(s.slice(i, i+w));
  return out.join('\n');
}

export function aaClassFor(aa){
  if(!aa || aa === '-') return 'aa-gap';
  if('*'.includes(aa)) return 'aa-stop';
  if('RKH'.includes(aa)) return 'aa-pos';
  if('DE'.includes(aa)) return 'aa-neg';
  if('GAVLIPFMW'.includes(aa)) return 'aa-hydro';
  if('STNQCY'.includes(aa)) return 'aa-polar';
  return 'aa-other';
}

export function renderTranslationRows(mol, offset=0){
  const s = mol.map(n => n.b).join('');
  let h = '';
  for(let rowStart = 0; rowStart < s.length; rowStart += 60){
    const chunk = s.slice(rowStart, rowStart + 60);
    const ntRow = mol.slice(rowStart, rowStart + 60)
      .map(n => `<span class="b${n.src}">${n.b}</span>`).join('');
    let aaRow = '';
    const phase = (rowStart + offset) % 3;
    for(let i = 0; i < chunk.length; i++){
      const pos = rowStart + i + offset;
      if(pos % 3 === 0 && i + 2 < chunk.length){
        const codon = s.slice(rowStart + i, rowStart + i + 3);
        const aa = (typeof CODONS !== 'undefined' ? CODONS[codon] : null) || '?';
        aaRow += `<span class="${aaClassFor(aa)}" style="display:inline-block;width:3ch;text-align:center">${aa}</span>`;
      } else if(pos % 3 !== 0){
        // skip — handled by codon start
      } else {
        aaRow += `<span style="display:inline-block;width:1ch"> </span>`;
      }
    }
    h += `<div class="strand seq">5'-${ntRow}-3'</div>`;
    if(aaRow) h += `<div class="strand seq aa-row">&nbsp;&nbsp;&nbsp;${aaRow}</div>`;
  }
  return h;
}

export function renderDNARows(mol){
  let h = '';
  for(let i = 0; i < mol.length; i += 60){
    const chunk = mol.slice(i, i+60);
    const top = chunk.map(n => `<span class="b${n.src}">${n.b}</span>`).join('');
    const bot = chunk.map(n => `<span class="b${n.src}">${(typeof comp === 'function' ? comp(n.b) : n.b)}</span>`).join('');
    h += `<div class="strand seq">5'-${top}-3'</div>`+
         `<div class="strand seq">3'-${bot}-5'</div>`;
  }
  return h;
}

export function renderFullSpliced(res){
  if(!res || !res.fullMol) return '';
  let h = '<div class="endbox" style="margin-top:12px"><h3>Mature coding sequence (V(D)J + constant region)</h3>';
  h += renderTranslationRows(res.fullMol);
  if(res.matureAA){
    h += `<div class="hint" style="margin-top:4px"><b>Protein:</b> `+
      res.matureAA.split('').map(aa=>`<span class="${aaClassFor(aa)}">${aa}</span>`).join('')+
      `</div>`;
  }
  h += '</div>';
  return h;
}

export function renderIGLConstantPreview(jSegment){
  if(!jSegment) return '';
  const constant=iglConstantForJ(jSegment);
  if(!constant) return '';
  const sequence=constant.matureSeq || constant.seq || '';
  return `<div class="endbox" style="margin-top:10px;border-left:3px solid var(--accent)">`+
    `<h3>Assigned λ constant domain — ${escHTML(constant.id)}</h3>`+
    `<div class="hint">Automatically determined by the selected J–C cassette (${escHTML(jSegment.id)} → ${escHTML(constant.gene)}). The user does not select the constant domain.</div>`+
    `<div class="hint mono" style="margin-top:6px"><b>Mature coding sequence</b></div>`+
    `<div class="strand seq wrappedSeq">5'-${escHTML(wrap60(sequence))}-3'</div>`+
    `<div class="hint mono" style="margin-top:6px"><b>Translation</b></div>`+
    `<div class="strand seq wrappedSeq">${escHTML(wrap60(translate(sequence)))}</div>`+
    `</div>`;
}

export function renderProteinChain(aaStr){
  if(!aaStr) return '';
  return aaStr.split('').map(aa => `<span class="${aaClassFor(aa)}">${aa}</span>`).join('');
}
