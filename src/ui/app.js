// Main application controller
// Imports biology and renders to DOM; wires up all event handlers.

import { escHTML, mkNT,
         storageGet, storageSet, parseStoredArray } from '../biology/core.js';
import { DATA, DATA_SRC, loadGermlineData } from '../biology/germline.js';
import { openHairpin, addN, tdtAllowed, free3OHAvailable,
         canFillCoding, canFillTemplate,
         fillCodingStrand, fillTemplateStrand,
         chewCodingStrand, chewTemplateStrand,
         partnerFillStep, canLigateHard, ligateJoinProducts,
         fillAndLigateGuided, guidedJunctionState,
         strandGaps, ohLen, endGeometry, overhangProfile, cloneEnd,
         junctionTerminalIndex, isWatsonPaired,
         assess,
         endIsBlunt, ligate, ligateMC, MAX_HAIRPIN_OFFSET } from '../biology/engine.js';
import {
  initKappaGenome, initLambdaGenome,
  kappaAvailableJIdsForGenome, lambdaAvailableJIdsForGenome,
  applyKappaRearrangement, applyLambdaRearrangement,
  kappaGenomeSummary, lambdaGenomeSummary
} from '../biology/light-genome.js';
import { annotateIGLLocusMetadata as annotateIGLMetadata, iglCassetteForJ } from '../biology/igl.js';
import { trbJAllowedForD } from '../biology/segment-rules.js';
import { getSegmentPool } from './segment-pool.js';
import { initMonteCarloPanel } from './monte-carlo-panel.js';
import {
  getSavedChains, bumpStats, bumpCellStarted, bumpCellSuccess,
  saveSuccess, saveReceptor, renderStats, resetStats
} from './statistics.js';
import { PLAN, LINEAGE, MODE_DESC, SPACER } from '../data/segments.js';
import { renderColoredLines, renderColoredText, renderEnd, renderEndLegacy,
         hairpinMetrics, tdtCutX, hairpinSVG,
         renderTranslationRows, renderDNARows, renderFullSpliced,
         renderProteinChain, wrap60, aaClassFor, renderIGLConstantPreview } from './render.js';
import { synapseStatus,  renderProgress, renderSynapseDiagram } from './synapse.js';

const $ = id => document.getElementById(id);
let S = null;

// ── Mode description ──────────────────────────────────────────────────────────
function updateModeDesc() {
  const sel = $('modeSel');
  if (sel && $('modeDesc')) $('modeDesc').innerHTML = MODE_DESC[sel.value] || '';
}

function log(message, type='sys'){
  const entry = document.createElement('div');
  entry.className = `i-${type}`;
  entry.textContent = String(message);
  const panel = $('log');
  panel.append(entry);
  panel.scrollTop = panel.scrollHeight;
}

function dispatchUIAction(event){
  const control = event.target.closest('[data-action]');
  if(!control || control.disabled) return;

  const {action, key, base, end, cut, slot, group, index, id, locus} = control.dataset;
  switch(action){
    case 'add-tdt': window.addTdTBase(key, base); break;
    case 'ligate': window.doLigate(); break;
    case 'fill-coding': window.fillCoding(key); break;
    case 'fill-template': window.fillTemplate(key); break;
    case 'chew-coding': window.chewCoding(key); break;
    case 'chew-template': window.chewTemplate(key); break;
    case 'fill-partner': window.fillPartner(); break;
    case 'pick-segment': window.pickSeg(slot, group, Number(index)); break;
    case 'copy-sequence': window.copySequence(id); break;
    case 'start-again': window.startAgain(); break;
    case 'choose-light': window.chooseLight(locus); break;
    case 'save-bcr': window.saveBCR(); break;
    case 'next-locus': window.nextLocus(); break;
    case 'edit-locus': window.editLocus(); break;
    case 'other-allele': window.otherAllele(); break;
    case 'died': window.died(); break;
    case 'cut-hairpin':
      if(control.getAttribute('aria-disabled') !== 'true'){
        (end === 'L' ? window.cutL : window.cutR)(Number(cut));
      }
      break;
  }
}

function dispatchUIKeydown(event){
  if(event.key !== 'Enter' && event.key !== ' ') return;
  const control = event.target.closest('[data-action][role="button"]');
  if(!control) return;
  event.preventDefault();
  control.click();
}

// ── App init ──────────────────────────────────────────────────────────────────

function exportFASTA(){
  const chains = getSavedChains();
  const out = [];
  chains.forEach(c => {
    out.push('>' + c.id + '|cell=' + c.cellId + '|lineage=' + c.lineage + '|locus=' + c.locus + '|role=' + c.role + '|V=' + (c.V||'') + '|J=' + (c.J||''));
    out.push(wrap60(c.seq));
  });
  if(!out.length){ alert('No completed rearrangements to export.'); return; }
  const blob = new Blob([out.join('\n') + '\n'], {type:'text/plain'});
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url; a.download = 'vdj_recombined_chains.fasta'; a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

export function initApp() {
  loadGermlineData();
  annotateIGLMetadata();
  const dse = $('dataSrc');
  if (dse) dse.innerHTML = `Germline and reference sequences: <b>${escHTML(DATA_SRC)}</b>. Human immunoglobulin and T-cell receptor reference annotations are maintained separately from the rearrangement engine.`;
  updateModeDesc();
  $('modeSel').addEventListener('change', updateModeDesc);
  document.addEventListener('click', dispatchUIAction);
  document.addEventListener('keydown', dispatchUIKeydown);
  $('startBtn').addEventListener('click', () => {
    const mode = $('modeSel').value;
    if (mode === 'basic') { newCell('basic', 'B'); }
    else { $('setupPanel').style.display='none'; $('lineagePanel').style.display='block'; }
  });
  $('lineageBtns').addEventListener('click', e => {
    const btn = e.target.closest('[data-lin]');
    if (btn) newCell($('modeSel').value, btn.dataset.lin);
  });
  $('restartBtn').addEventListener('click', restartToSetup);
  $('resetStats').addEventListener('click', () => {
    resetStats();
  });
  $('exportBtn').addEventListener('click', exportFASTA);
  initMonteCarloPanel();
  renderStats();
}

// ── SESSION + UI ─────────────────────────────────────────────────
/* ---------- session ---------- */
function newCell(mode, lin){
  S = {
    mode, lin,
    locusIdx: 0,
    alleleIdx: 0,
    editCount: 0,
    step: 0,
    revealed: true,
    sel: {},
    ends: {},
    tdt: {L:'',R:''},
    tdtAdded: {L:'',R:''},
    tdtBase: {L:null,R:null},
    endOps: {L:[],R:[]},
    muUsed: false,
    dj: null,
    djJSeg: null,
    editHistory: [],
    kappaGenome: initKappaGenome(),
    lambdaGenome: initLambdaGenome(),
    lightAlleles: {IGK:[{active:true,editing:0,genome:initKappaGenome()},{active:true,editing:0,genome:initKappaGenome()}], IGL:[{active:true,editing:0,genome:initLambdaGenome()},{active:true,editing:0,genome:initLambdaGenome()}]},
    chains: {heavy:null, light:null},
    history: [],
    done: false
  };
  S.cellId = nextCellId();
  bumpCellStarted(S.lin);
  renderAll();
  scrollTopSoon();
}

function nextCellId(){
  try {
    const k='vdj_cell_counter_v24';
    const n=(parseInt(storageGet(k)||'0',10)||0)+1;
    storageSet(k,String(n));
    return 'LYMPH-' + String(n).padStart(6,'0');
  } catch(e){ return 'LYMPH-' + Date.now(); }
}

function curLocus(){
  if(S.mode === 'basic') return 'IGH';
  if(S.mode === 'easy') return LINEAGE[S.lin].loci[S.locusIdx];
  return LINEAGE[S.lin].loci[S.locusIdx];
}
function curPlan(){ return PLAN[curLocus()]; }

function stageName(){
  const p = curPlan();
  const st = p.steps[S.step];
  if(!st) return 'Complete';
  return st[0] + ' \u2192 ' + st[1];
}

function renderAll(){
  $('versionPill').textContent = 'v3.1.0';
  $('modePill').textContent = S ? `mode: ${S.mode}` : '';
  renderCellState();
  renderStage();
  renderStats();
  updateSynapseWorkshop();
}

function lightAlleleState(locus, idx=S.alleleIdx){
  return S && S.lightAlleles && S.lightAlleles[locus] ? S.lightAlleles[locus][idx] : null;
}
function syncCurrentLightGenome(){
  const locus=curLocus();
  if(locus==='IGK' || locus==='IGL'){
    const st=lightAlleleState(locus);
    if(st){
      if(locus==='IGK') S.kappaGenome=st.genome;
      else S.lambdaGenome=st.genome;
    }
  }
}
function lightStateHasSites(locus, idx){
  const st=lightAlleleState(locus,idx);
  if(!st || !st.active || !st.genome) return false;
  const v=st.genome.v && st.genome.v.length;
  const j=locus==='IGK' ? kappaAvailableJIdsForGenome(st.genome).size : lambdaAvailableJIdsForGenome(st.genome).size;
  return !!(v && j);
}
function activeLightChoices(locus){
  return [0,1].filter(i=>lightStateHasSites(locus,i));
}
function activateLightAllele(locus,idx){
  const st=lightAlleleState(locus,idx); if(!st || !st.active) return false;
  S.locusIdx=locus==='IGK'?1:2; S.alleleIdx=idx; S.editCount=st.editing; S.editHistory=[];
  syncCurrentLightGenome(); resetJoin();
  log(`Beginning ${locus==='IGK'?'κ':'λ'} light-chain rearrangement on allele ${idx+1}.`, 'ok');
  return true;
}

function renderCellState(){
  if(!S){ $('cellState').textContent = 'No cell. Press Start.'; $('alleleList').innerHTML=''; return; }
  const L = LINEAGE[S.lin];
  $('cellState').innerHTML = `<b>${escHTML(L.name)}</b><br>Current locus: <b>${escHTML(curLocus())}</b> `
    + `(${escHTML(L.label[curLocus()] || curLocus())})<br>${S.mode === 'basic' ? 'Defined segment set' : `Allele ${S.alleleIdx + 1} of 2`}`
    + (curPlan().edit ? `<br>\u03BA editing attempts used: ${S.editCount}` : '');
  let h = '';
  L.loci.forEach(loc => {
    const rec = S.history.filter(x => x.locus === loc);
    const won = rec.some(x => x.ok);
    const cls = won ? 'won' : (loc === curLocus() ? 'active' : '');
    h += `<div class="allele ${cls}"><span>${L.label[loc] || loc}</span><span>${won ? 'functional' : rec.length + ' attempt(s)'}</span></div>`;
    if(S.lin==='B' && (loc==='IGK'||loc==='IGL')){
      [0,1].forEach(i=>{ const st=lightAlleleState(loc,i); const available=lightStateHasSites(loc,i); const here=(curLocus()===loc&&S.alleleIdx===i); h += `<div class="allele ${here?'active':''} ${available?'':'spent'}" style="margin-left:10px"><span>${L.label[loc] || loc} allele ${i+1}</span><span>${available?'active':'exhausted'}</span></div>`; });
    }
  });
  $('alleleList').innerHTML = h;
}

function renderStage(){
  if(!S || S.done){ return; }
  $('stagePanel').style.display = 'block';
  const p = curPlan(), st = p.steps[S.step];
  $('stageTitle').textContent = `${curLocus()} \u2014 ${stageName()}`;
  const body = $('stageBody');

  /* ---- phase 1: segment selection ---- */
  if(!S.sel.left || !S.sel.right){
    const needD = st[0] === 'D';
    let html = '';
    if(S.step === 0 && p.D){
      /* D->J : pick D and J */
      $('stageHint').textContent = 'The 12/23 rule forbids direct V\u2192J here. Select a D and a J segment; RAG1/2 will synapse their RSSs.';
      html += pickerHTML('left',  p.D, 'D segment');
      html += pickerHTML('right', p.J, 'J segment');
    } else if(S.step === 0){
      $('stageHint').textContent = 'This locus has no D segments. Select a V and a J segment.';
      html += pickerHTML('left',  p.V, 'V segment');
      html += pickerHTML('right', p.J, 'J segment');
    } else {
      /* V -> DJ : V only. FIX 4. */
      $('stageHint').textContent = 'The DJ intermediate is now fixed. Its 5\u2032 RSS (12 spacer) can synapse with a V 3\u2032 RSS (23 spacer). Select a V segment only.';
      html += `<div class="endbox"><h3>DJ intermediate (fixed)</h3><div class="strand seq wrappedSeq">`
            + renderColoredLines(S.dj, 60) + `</div></div>`;
      html += pickerHTML('left', p.V, 'V segment');
      S.sel.right = {fixed:true};
    }
    body.innerHTML = html;
    $('molPanel').style.display = 'none';
    return;
  }

  /* ---- phase 2..: Artemis opening and end processing ---- */
  const leftNT=S.leftNT,rightNT=S.rightNT;
  let html='';
  const Le=S.ends.L,Re=S.ends.R;

  if(S.mode==='basic' || S.mode==='easy'){
    html += `<div class="hairpinGrid">`;
    html += `<div class="hairpinCell"><div class="hint">Left coding end &mdash; click directly on the hairpin to choose an Artemis opening (maximum &plusmn;4 nt)</div>`
      + hairpinSVG(leftNT,'right',Le?Le.cut:null,'L',S.muUsed) + `</div>`;
    html += `<div class="hairpinCell"><div class="hint">Right coding end &mdash; click directly on the hairpin to choose an Artemis opening (maximum &plusmn;4 nt)</div>`
      + hairpinSVG(rightNT,'left',Re?Re.cut:null,'R',S.muUsed) + `</div></div>`;
    if(Le&&Re){
      const leftHP=hairpinMetrics(leftNT,'right'),rightHP=hairpinMetrics(rightNT,'left');
      const leftCutX=tdtCutX(leftNT,'right',Le.cut),rightCutX=tdtCutX(rightNT,'left',Re.cut);
      html += `<div class="tdtGrid">`;
      const basicTdTButtons = (key,e) => {
        if(!free3OHAvailable(e)) return `<span class="hint bad">free 3'- OH unavailable</span>`;
        return `<span class="tdtBaseGroup" role="group" aria-label="Add N nucleotide at ${key==='L'?'left':'right'} coding end">`+
          ['A','G','C','T'].map(base => `<button type="button" class="tdtBase" data-action="add-tdt" data-key="${key}" data-base="${base}" aria-label="Add ${base} N nucleotide with TdT">${base}</button>`).join('')+
          `</span>`;
      };
      html += `<div class="tdtCell"><div class="tdtTrack" style="width:${leftHP.w}px"><div class="tdtEntry" style="left:${leftCutX}px"><span>Add N with TdT</span>${basicTdTButtons('L',Le)}</div></div></div>`;
      html += `<div class="tdtCell"><div class="tdtTrack" style="width:${rightHP.w}px"><div class="tdtEntry" style="left:${rightCutX}px"><span>Add N with TdT</span>${basicTdTButtons('R',Re)}</div></div></div></div><div class="hint">Click A, G, C, or T to add one nontemplated nucleotide at a time. Buttons are disabled when the coding end has no accessible 3'-OH.</div>`;
      html += `<div class="row" style="margin-top:10px"><button type="button" class="primary" data-action="ligate">Fill in &amp; ligate</button></div>`;
    }
  } else {
    html += `<div class="hint"><b>Open hairpin with Artemis</b> &mdash; click a hairpin or a cleavage boundary between bases. In Hard mode, 3′ overhangs can also be resolved by partner/end-bridging synthesis; chewing is only one possible NHEJ pathway.</div>`;
    html += `<div class="hairpinGrid">`;
    html += `<div class="hairpinCell"><div class="hint">Left coding end</div>${hairpinSVG(leftNT,'right',Le?Le.cut:null,'L',S.muUsed)}</div>`;
    html += `<div class="hairpinCell"><div class="hint">Right coding end</div>${hairpinSVG(rightNT,'left',Re?Re.cut:null,'R',S.muUsed)}</div></div>`;

    function actionPanel(key,e,label){
      if(!e) return `<div class="endActions"><h4>${label}</h4><div class="actionStatus">Open the hairpin with Artemis first.</div></div>`;
      const st=actionState(e), g=st.g;
      const ntArr=key==='L'?leftNT:rightNT, hpSide=key==='L'?'right':'left';
      const hp=hairpinMetrics(ntArr,hpSide), cutX=tdtCutX(ntArr,hpSide,e.cut);
      const tdtButtons = ['A','G','C','T'].map(base =>
        `<button type="button" class="tdtBase" data-action="add-tdt" data-key="${key}" data-base="${base}" ${st.tdt && !S.muUsed?'':'disabled'} aria-label="Add ${base} N nucleotide with TdT">${base}</button>`
      ).join('');
      const tdtContent = `<div class="tdtAction"><span>Add N- (nontemplated) nucleotides with TdT</span>${tdtButtons}${S.muUsed?`<span class="hint bad">end processing complete</span>`:(st.tdt?"":`<span class="hint bad">free 3&#39;- OH unavailable</span>`)}</div>`;
      const fillC=canFillCoding(e), fillT=canFillTemplate(e);
      const partnerFill=Le&&Re&&!S.muUsed&&!!partnerFillStep(Le,Re);
      const canChewC=junctionTerminalIndex(e,'top')>=0, canChewT=junctionTerminalIndex(e,'bottom')>=0;
      let status=g.blunt?'End is blunt.':[];
      if(!g.blunt){
        if(fillC) status.push('coding-strand 3′-OH has an available template base.');
        if(fillT) status.push('template-strand 3′-OH has an available template base.');
        if(!fillC&&!fillT) status.push('No templated polymerase extension is available at this end.');
      }
      const locked=S.muUsed;
      const dis=x=>locked?'disabled':(x?'':'disabled');
      return `<div class="endActions"><h4>${label}</h4><div class="actionRow tdtAction">${tdtContent}</div><div class="actionRow" style="margin-top:7px">`+
        `<button data-action="fill-coding" data-key="${key}" ${dis(fillC)}>Fill in coding strand</button>`+
        `<button data-action="fill-template" data-key="${key}" ${dis(fillT)}>Fill in template strand</button>`+
        `<button data-action="chew-coding" data-key="${key}" ${dis(canChewC)}>Exonuclease activity (chew back) coding strand</button>`+
        `<button data-action="chew-template" data-key="${key}" ${dis(canChewT)}>Exonuclease activity (chew back) template strand</button>`+
        `</div><div class="actionRow" style="margin-top:10px">${partnerFill ? `<button class="primary" data-action="fill-partner">Pol μ-like end-bridging fill — complete junction</button>` : (locked ? `<button disabled>Pol μ-like end-bridging completed</button>` : `<button disabled>Pol μ-like end-bridging unavailable</button>`)}</div><div class="actionStatus">${locked ? 'End processing is complete. The double-stranded junction is ready for ligation.' : (Array.isArray(status)?status.join(' '):status)}</div></div>`;
    }
    html += `<div class="hairpinGrid" style="margin-top:10px">`;
    html += `<div class="hairpinCell">${actionPanel('L',Le,'Left coding end')}</div>`;
    html += `<div class="hairpinCell">${actionPanel('R',Re,'Right coding end')}</div></div>`;
    if(Le&&Re){
      const ligOK=canLigateHard(Le,Re);
      html += `<div class="row" style="margin-top:10px"><button type="button" class="primary" data-action="ligate" ${ligOK?'':'disabled'}>Ligate with XRCC4-DNA Ligase IV</button></div>`;
      if(!ligOK) html += `<div class="hint">Ligation is available only when both coding ends are blunt or carry complementary overhangs. Resolve the end geometry first.</div>`; else html += `<div class="hint ok">Both coding ends are compatible substrates for Ligase IV.</div>`;
    } else if(Le&&Re){
      html += `<div class="hint">Hard mode models NHEJ end bridging: Pol μ-like synthesis extends an available 3′-OH 5′→3′ while interacting with the opposing end. Compatible overhangs can then be ligated without forcing exonuclease chewing.</div>`;
    }
  }

  html += `<div id="endSeqPanel" style="margin-top:10px">`;
  if(Le) html += renderEnd(Le,'Left coding end');
  if(Le&&Re) html += `<div class="gapnote">NOT YET JOINED</div>`;
  if(Re) html += renderEnd(Re,'Right coding end');
  if(!Le&&!Re) html += `<div class="hint">Open either hairpin above to reveal its double-stranded coding end here.</div>`;
  html += `</div>`;
  if(S.jSeg&&curLocus()==='IGL') html += renderIGLConstantPreview(S.jSeg);
  body.innerHTML=html;
  $('molPanel').style.display='none';
}

function pickerHTML(slot, group, title){
  const arr = getSegmentPool(group, S.mode, S, curLocus());
  let h = `<div class="hint">${title}${S.mode === 'basic' ? ' — defined segment set' : ''}</div><div class="picker">`;
  arr.forEach((r, i) => {
    const ps = (r.func || 'F') === 'P' ? ' pseudo' : '';
    const selected = S.sel[slot] && !S.sel[slot].fixed && S.sel[slot].id === r.id;
    h += `<div class="seg${ps}${selected ? ' sel' : ''}" data-action="pick-segment" data-slot="${slot}" data-group="${group}" data-index="${i}">`
       + `<span class="nm">${escHTML(segLabel(r, i))}</span>`
       + `<span class="fn">${r.func || 'F'}</span></div>`;
  });
  return h + `</div>`;
}

function segLabel(segment, index){
  return segment.id || segment.allele || `segment ${index + 1}`;
}

window.pickSeg = function(slot, group, i){
  const r = getSegmentPool(group, S.mode, S, curLocus())[i];
  if(!r) return;
  S.sel[slot] = r;
  S.sel[slot + 'Group'] = group;
  if(curLocus()==='TRB' && S.step===0 && group==='TRBD' && S.sel.right && !trbJAllowedForD(r, S.sel.right)){
    delete S.sel.right; delete S.sel.rightGroup;
    S.jSeg = null; S.leftNT = null; S.rightNT = null;
    log(`TRBJ selection reset: ${r.id} is restricted to the TRBJ2 family for this normal pathway.`, 'sys');
  }
  log(`Selected ${segLabel(r, i)} (${group})`, 'sys');
  const p = curPlan(), st = p.steps[S.step];

  if(S.step === 0){
    if(S.sel.left && S.sel.right && !S.sel.right.fixed){
      const g1 = S.sel.leftGroup, g2 = S.sel.rightGroup;
      const s1 = SPACER[g1].p3, s2 = SPACER[g2].p5;
      if(s1 === s2){
        log(`12/23 violation: ${s1} with ${s2}. RAG cannot synapse these.`, 'bad');
        alert(`12/23 rule violation: both RSSs carry a ${s1} bp spacer. Try again.`);
        S.sel = {};
        renderStage();
        return;
      }
      S.leftNT  = mkNT(S.sel.left.seq,  st[0] === 'D' ? 'D' : 'V');
      S.rightNT = mkNT(S.sel.right.seq, 'J');
      S.jSeg = S.sel.right;
      if(curLocus()==='IGL'){ const jc=iglCassetteForJ(S.jSeg); if(jc) log(`Selected ${jc.j} is genomically paired with ${jc.c}; the constant region is assigned automatically.`, 'sys'); }
      log(`RAG1/2 synapsed ${s1}/${s2} RSSs, cleaved, hairpins formed.`, 'ok');
    }
  } else {
    S.leftNT  = mkNT(S.sel.left.seq, 'V');
    S.rightNT = S.dj;
    S.jSeg = S.djJSeg || S.jSeg;
    log('RAG1/2 synapsed V (23) with DJ (12), hairpins formed.', 'ok');
  }
  renderStage();
};

function replayEnd(base,ops){
  let e=base;
  for(const op of (ops||[])){
    if(op.type==='tdt') e=addN(e,op.bases);
    else if(op.type==='fillCoding') e=fillCodingStrand(e);
    else if(op.type==='fillTemplate') e=fillTemplateStrand(e);
    else if(op.type==='partnerFill') { /* partner fills are replayed at the paired-junction level, not per-end */ }
    else if(op.type==='chewCoding') e=chewCodingStrand(e);
    else if(op.type==='chewTemplate') e=chewTemplateStrand(e);
  }
  return e;
}
function setEndOps(key,ops){
  const base=S.tdtBase && S.tdtBase[key];
  if(!base) return false;
  S.endOps=S.endOps||{L:[],R:[]};
  S.endOps[key]=ops;
  S.ends[key]=replayEnd(base,ops);
  return true;
}
function addEndOperation(key,type){
  const e=S.ends[key];
  if(!e) return false;
  let next=e;
  if(type==='fillCoding') next=fillCodingStrand(e);
  else if(type==='fillTemplate') next=fillTemplateStrand(e);
  else if(type==='chewCoding') next=chewCodingStrand(e);
  else if(type==='chewTemplate') next=chewTemplateStrand(e);
  if(next===e) return false;
  const ops=(S.endOps&&S.endOps[key] ? S.endOps[key].slice() : []);
  ops.push({type});
  return setEndOps(key,ops);
}
function replaceTdTOperation(key,bases){
  const clean=(bases||'').toUpperCase().replace(/[^ACGT]/g,'');
  const ops=(S.endOps&&S.endOps[key] ? S.endOps[key].slice() : []);
  const idx=ops.findIndex(o=>o.type==='tdt');
  if(idx>=0){
    if(clean) ops[idx]={type:'tdt',bases:clean};
    else ops.splice(idx,1);
  } else if(clean){
    // TdT can only be introduced when the current end has a free 3'-OH.
    if(!tdtAllowed(S.ends[key])) return false;
    ops.push({type:'tdt',bases:clean});
  }
  return setEndOps(key,ops);
}
function actionState(e){
  if(!e) return {g:{topMissing:0,bottomMissing:0,blunt:false},tdt:false};
  return {g:strandGaps(e),tdt:tdtAllowed(e)};
}

window.cutL = function(c){
  S.ends.L=openHairpin(S.leftNT,'right',c);
  S.tdtBase=S.tdtBase||{}; S.tdtBase.L=S.ends.L;
  S.endOps=S.endOps||{L:[],R:[]}; S.endOps.L=[];
  S.tdt={L:'',R:S.tdt?.R||''}; S.tdtAdded={L:'',R:S.tdtAdded?.R||''};
  afterCut('left',c);
};
window.cutR = function(c){
  S.ends.R=openHairpin(S.rightNT,'left',c);
  S.tdtBase=S.tdtBase||{}; S.tdtBase.R=S.ends.R;
  S.endOps=S.endOps||{L:[],R:[]}; S.endOps.R=[];
  S.tdt={L:S.tdt?.L||'',R:''}; S.tdtAdded={L:S.tdtAdded?.L||'',R:''};
  afterCut('right',c);
};
function afterCut(which,c){
  const e=which==='left'?S.ends.L:S.ends.R;
  if(!e){ alert('Cut position is beyond the end of this segment.'); return; }
  const k=Math.abs(c);
  log(`Artemis opened the ${which} hairpin at ${c===0?'the apex (blunt)':k+' nt past the apex'}${k?` → ${2*k} nt overhang, ${k} P nucleotide(s)`:''}`, 'sys');
  renderStage();
}
function refreshMolPanel(){
  const panel=$('endSeqPanel'); if(!panel) return;
  const Le=S.ends.L,Re=S.ends.R; let h='';
  if(Le) h+=renderEnd(Le,'Left coding end');
  if(Le&&Re) h+=`<div class="gapnote">NOT YET JOINED</div>`;
  if(Re) h+=renderEnd(Re,'Right coding end');
  if(!Le&&!Re) h=`<div class="hint">Open either hairpin above to reveal its double-stranded coding end here.</div>`;
  panel.innerHTML=h;
}
window.typeTdT=function(which,el){
  const key=which==='L'?'L':'R';
  const raw=(el.value||'').toUpperCase();
  if(S.mode==='basic'){
    const clean=raw.replace(/[^ACGT]/g,'');
    el.value=clean; S.tdt[key]=clean;
    if(!S.ends[key]) return;
    if(!clean){
      replaceTdTOperation(key,'');
      S.tdtAdded[key]='';
      renderStage();
      return;
    }
    if(!tdtAllowed(S.ends[key]) && !(S.endOps?.[key]||[]).some(o=>o.type==='tdt')) return;
    if(replaceTdTOperation(key,clean)){
      S.tdtAdded[key]=clean;
      log(`TdT added ${clean} to the ${key==='L'?'left':'right'} end (5'->3').`,'sys');
      refreshMolPanel();
      renderStage();
    }
  }
};
window.addTdTBase=function(which,base){
  const key=which==='L'?'L':'R';
  if(!/^[ACGT]$/.test(base) || !S.ends[key] || !tdtAllowed(S.ends[key])) return;
  const ops=(S.endOps&&S.endOps[key] ? S.endOps[key].slice() : []);
  ops.push({type:'tdt',bases:base});
  if(setEndOps(key,ops)){
    S.tdtAdded[key]=(S.tdtAdded[key]||'')+base;
    log(`TdT added ${base} to the ${key==='L'?'left':'right'} end (5'->3').`,'sys');
    renderStage();
  }
};
window.fillCoding=function(which){
  const key=which==='L'?'L':'R';
  if(addEndOperation(key,'fillCoding')){ log(`Filled one base on the coding strand at the ${key==='L'?'left':'right'} end.`,'sys'); renderStage(); }
};
window.fillTemplate=function(which){
  const key=which==='L'?'L':'R';
  if(addEndOperation(key,'fillTemplate')){ log(`Filled one base on the template strand at the ${key==='L'?'left':'right'} end.`,'sys'); renderStage(); }
};
window.chewCoding=function(which){
  const key=which==='L'?'L':'R';
  if(addEndOperation(key,'chewCoding')){ log(`Exonuclease activity removed one coding-strand base at the ${key==='L'?'left':'right'} end.`,'sys'); renderStage(); }
};
window.chewTemplate=function(which){
  const key=which==='L'?'L':'R';
  if(addEndOperation(key,'chewTemplate')){ log(`Exonuclease activity removed one template-strand base at the ${key==='L'?'left':'right'} end.`,'sys'); renderStage(); }
};
window.fillPartner=function(){
  if(S.muUsed || !S.ends.L || !S.ends.R) return;
  const step=partnerFillStep(S.ends.L,S.ends.R);
  if(!step) return;
  /* A Hard-mode bridge is terminal in the teaching workflow. Never leave the
     UI saying that processing is complete if the resulting physical ends are
     not actually ligatable. */
  if(!canLigateHard(step.left,step.right) || !isWatsonPaired(step.left) || !isWatsonPaired(step.right)){
    log('Pol μ-like end-bridging did not produce a valid ligation substrate; no state change was made.','bad');
    renderStage();
    return;
  }
  S.ends.L=step.left; S.ends.R=step.right;
  S.muUsed=true;
  log(`Pol μ-like end-bridging synthesized ${step.count} complementary base${step.count===1?'':'s'} 5′→3′ across the paired DNA ends. The resulting ends are compatible for ligation.`,'sys');
  renderStage();
};
window.doLigate=function(){
  if(S.mode==='basic' || S.mode==='easy'){
    const joined=fillAndLigateGuided(S.ends.L,S.ends.R);
    if(!joined){
      log('The guided end-processing path could not produce two compatible ligation ends. No 3′→5′ synthesis or automatic exonuclease chewing is performed.','bad');
      renderStage(); return;
    }
    S.ends.L=joined.left; S.ends.R=joined.right;
    const mol=joined.mol;
    const p=curPlan();
    if(S.step===0&&p.D){
      S.dj=mol; S.djJSeg=S.jSeg; S.step=1; S.sel={}; S.ends={};
      S.tdt={L:'',R:''}; S.tdtAdded={L:'',R:''}; S.tdtBase={L:null,R:null}; S.endOps={L:[],R:[]}; S.muUsed=false;
      S.leftNT=null; S.rightNT=null; S.jSeg=S.djJSeg;
      log('Coding joint sealed. DJ intermediate formed; its 5′ RSS survives for V→DJ.','ok'); renderStage(); return;
    }
    finish(mol); return;
  }
  if(!S.ends.L||!S.ends.R) return;
  if(!canLigateHard(S.ends.L,S.ends.R)){ log('These coding ends are not yet ligatable: both must be blunt or carry complementary overhangs.','bad'); renderStage(); return; }
  const mol=ligateJoinProducts(S.ends.L,S.ends.R); if(!mol) return;
  const p=curPlan();
  if(S.step===0&&p.D){
    S.dj=mol; S.djJSeg=S.jSeg; S.step=1; S.sel={}; S.ends={};
    S.tdt={L:'',R:''}; S.tdtAdded={L:'',R:''}; S.tdtBase={L:null,R:null}; S.endOps={L:[],R:[]}; S.muUsed=false;
    S.leftNT=null; S.rightNT=null; S.jSeg=S.djJSeg;
    log('Coding joint sealed by XRCC4-DNA Ligase IV. DJ intermediate formed; its 5→ RSS survives for V→DJ.','ok'); renderStage(); return;
  }
  finish(mol);
};

function finish(mol){
  const res = assess(mol, S.jSeg, curLocus());
  S.revealed = true;
  const locus = curLocus();
  const attempt = {locus, ok: res.ok, seq: res.seq, V: S.sel.left, J: S.sel.right && !S.sel.right.fixed ? S.sel.right : S.jSeg};
  S.history.push(attempt);
  bumpStats(S.lin, locus, res.ok);
  if(res.ok) {
    const role = chainRole(S.lin, locus);
    const chainId = `${S.cellId}-${role}`;
    const chain = {id:chainId, cellId:S.cellId, lineage:S.lin, locus, role, seq: res.fullSeq || res.seq, aa: res.fullAA || ((res.variableAA || '') + ((res.constant && res.constant.aa) || '')), V: S.sel.left && S.sel.left.id, J: S.jSeg && S.jSeg.id, C: res.constant && res.constant.gene, CAllele: res.constant && res.constant.id, CAccession: res.constant && res.constant.accession, t:Date.now()};
    saveSuccess(chain);
    if(role === 'heavy' || role === 'beta' || role === 'delta') S.chains.heavy = chain;
    if(role === 'light' || role === 'alpha' || role === 'gamma') S.chains.light = chain;
    log(`Functional ${locus} chain produced (${chain.id}).`, 'ok');
    if(S.chains.heavy && S.chains.light){
      saveReceptor(S.lin, S.chains.heavy, S.chains.light, S.cellId);
      bumpCellSuccess(S.lin);
      log(`Complete ${LINEAGE[S.lin].name} receptor assembled: ${S.cellId}.`, 'ok');
    }
  } else {
    log(`${locus} rearrangement failed: ${res.reason}`, 'bad');
  }
  showResult(res);
}
function chainRole(lin,locus){
  if(lin==='B') return locus==='IGH'?'heavy':'light';
  if(lin==='ab') return locus==='TRB'?'beta':'alpha';
  return locus==='TRD'?'delta':'gamma';
}
window.copySequence = function(id){
  const el=$(id);
  if(!el) return;
  el.select();
  el.setSelectionRange(0,el.value.length);
  if(navigator.clipboard && navigator.clipboard.writeText){
    navigator.clipboard.writeText(el.value)
      .then(()=>log('Sequence copied to clipboard.','ok'))
      .catch(()=>document.execCommand('copy'));
  } else {
    document.execCommand('copy');
    log('Sequence copied to clipboard.','ok');
  }
};
function showResult(res){
  $('resultPanel').style.display='block';
  let h=`<div class="big ${res.ok?'ok':'bad'}">${res.ok?'✓ Functional':'✕ Non-functional'}</div>`+
    `<div class="hint">${escHTML(res.reason)}</div>`+
    (res.jStart!=null ? `<div class="hint">J segment: nt ${res.jStart+1}–${res.jEnd}.`+(res.junctionCodon?` J-C splice codon: <b>${escHTML(res.junctionCodon)}</b> → <b>${escHTML(res.junctionAA)}</b>.`:'')+`</div>`:'')+
    renderFullSpliced(res);
  if(res.ok && res.fullSeq){
    h += `<div class="fasta" style="margin-top:10px"><b>Copyable chain coding sequence</b><div class="hint">Actual rearranged variable + constant-region nucleotide sequence used by the engine. Wrapped at 60 nt.</div>`+
      `<textarea id="copySeq" readonly>${escHTML(wrap60(res.fullSeq))}</textarea>`+
      `<div class="row" style="margin-top:6px"><button data-action="copy-sequence" data-id="copySeq">Copy sequence</button></div></div>`;
  }
  const p=curPlan(), L=LINEAGE[S.lin];
  if(res.ok){
    /* Basic mode intentionally ends after the heavy-chain demonstration.
       Do not expose the full B-cell light-chain decision tree here: Basic is
       a teaching restart workflow, not the allele-tracking pathway used by
       Easy/Hard. */
    if(S.mode === 'basic') {
      h += `<div class="row"><button class="primary" data-action="start-again">Restart Basic mode</button></div>`;
    } else if(S.chains.heavy && S.chains.light){
      const pairName = S.lin==='B' ? 'B-cell receptor' : (S.lin==='ab' ? 'αβ T-cell receptor' : 'γδ T-cell receptor');
      h += `<div class="big ok" style="margin-top:14px;font-size:20px">🎉 You made a complete ${pairName}!</div>`+
           `<div class="hint">Paired chains ${escHTML(S.chains.heavy.id)} + ${escHTML(S.chains.light.id)} define lymphocyte ${escHTML(S.cellId)}.</div>`+
           `<div class="row"><button class="primary" data-action="start-again">Make another cell</button></div>`;
    } else if(S.lin === 'B' && curLocus() === 'IGH'){
      const k=activeLightChoices('IGK'), l=activeLightChoices('IGL');
      h += `<div class="big ok" style="margin-top:14px;font-size:20px">Heavy chain complete!</div>`+
           `<div class="hint">Choose an active light-chain locus. Only alleles that still have usable V/J-C recombination sites are offered.</div>`+
           `<div class="row">${k.length?`<button class="primary" data-action="choose-light" data-locus="IGK">Try Igκ</button>`:''}${l.length?`<button class="primary" data-action="choose-light" data-locus="IGL">Try Igλ</button>`:''}</div>`;
    } else if(S.lin === 'B' && (curLocus() === 'IGK' || curLocus() === 'IGL')){
      const locus=curLocus(), other=locus==='IGK'?'IGL':'IGK';
      const otherChoices=activeLightChoices(other);
      h += `<div class="big ok" style="margin-top:14px;font-size:20px">Light chain complete!</div>`+
           `<div class="hint">Productive ${locus==='IGK'?'κ':'λ'} chain generated. The B-cell receptor is now complete.</div>`+
           `<div class="row"><button class="primary" data-action="save-bcr">Save complete BCR</button><button data-action="start-again">New cell</button></div>`;
    } else {
      const next=(S.mode==='basic')?null:L.loci[S.locusIdx+1];
      h += next ? `<div class="row"><button class="primary" data-action="next-locus">Proceed to ${escHTML(L.label[next])}</button></div>` : `<div class="row"><button class="primary" data-action="start-again">New cell</button></div>`;
    }
  } else {
    if(S.mode === 'basic') {
      h += `<div class="row"><button class="primary" data-action="start-again">Restart Basic mode</button></div>`;
    } else if(S.lin === 'B' && (curLocus()==='IGK'||curLocus()==='IGL')) {
      const locus=curLocus(), other=locus==='IGK'?'IGL':'IGK';
      const st=lightAlleleState(locus), currentActive=lightStateHasSites(locus,S.alleleIdx);
      const editAvail=currentActive && ((locus==='IGK'&&kappaEditAvailable()) || (locus==='IGL'&&lambdaEditAvailable()));
      const otherAlleles=activeLightChoices(locus).filter(i=>i!==S.alleleIdx);
      const otherLocus=activeLightChoices(other);
      h += `<div class="hint"><b>Recombination failed.</b> Follow the remaining active options; exhausted alleles/loci are not offered again.</div>`;
      h += `<div class="row next-actions" style="gap:8px;flex-wrap:wrap;align-items:center">`;
      if(editAvail) h += `<button data-action="edit-locus">Receptor editing: use remaining RSSs</button>`;
      if(otherAlleles.length) h += `<button data-action="other-allele">Try ${locus==='IGK'?'the other κ allele':'the other λ allele'}</button>`;
      if(otherLocus.length) h += `<button data-action="choose-light" data-locus="${other}">Try Ig${other==='IGK'?'κ':'λ'}</button>`;
      if(!editAvail && !otherAlleles.length && !otherLocus.length) h += `<button class="danger" data-action="died">Kill cell — no active rearrangements remain</button>`;
      h += `</div>`;
      if(locus==='IGK'&&S.kappaGenome) h += `<div class="hint" style="margin-top:8px">${escHTML(kappaGenomeSummary(S.kappaGenome))}</div>`;
      if(locus==='IGL'&&S.lambdaGenome) h += `<div class="hint" style="margin-top:8px">${escHTML(lambdaGenomeSummary(S.lambdaGenome))}</div>`;
    } else {
      const otherAvail = S.alleleIdx < 1;
      const nl = L.loci[S.locusIdx+1];
      const nextAvail = S.alleleIdx>=1 && nl && S.locusIdx>0 && S.lin!=='B';
      h += `<div class="row next-actions" style="gap:8px;flex-wrap:wrap;align-items:center">`;
      if(otherAvail) h += `<button data-action="other-allele">Try the other allele</button>`;
      if(nextAvail) h += `<button data-action="next-locus">Switch to ${escHTML(L.label[nl])}</button>`;
      if(!otherAvail && !nextAvail) h += `<button class="danger" data-action="died">Kill cell — no active rearrangements remain</button>`;
      h += `</div>`;
    }
  }
  $('resultPanel').innerHTML=h; $('stagePanel').style.display='none'; $('molPanel').style.display='none'; renderCellState();
}

function scrollTopSoon(){ setTimeout(()=>window.scrollTo({top:0,left:0,behavior:'smooth'}),0); }
/* A failed rearrangement has already consumed the currently selected V/J pair.
   An editing button is therefore offered only if applying that failed join would
   leave at least one new V segment AND one new downstream J-C/J segment for a
   subsequent rearrangement. This prevents the UI from offering a dead-end edit
   when the current failed pair was the last available combination. */
function editWouldLeaveChoices(locus){
  if(!S || (locus!=='IGK' && locus!=='IGL')) return false;
  if(S.editCount>=4) return false;
  const g = locus==='IGK' ? S.kappaGenome : S.lambdaGenome;
  if(!g || !S.sel || !S.sel.left || !S.jSeg) return false;
  const vi = g.v.findIndex(x=>x.id===S.sel.left.id);
  const ji = g.j.findIndex(x=>x.id===S.jSeg.id);
  if(vi<0 || ji<0) return false;
  const state=g.v[vi];
  const remainingV = state.currentOrientation==='direct'
    ? g.v.slice(0,vi).length
    : g.v.slice(0,vi).length + g.v.slice(vi+1).length;
  const remainingJ = g.j.some(x => x.functional !== false && x.genomicOrder > g.j[ji].genomicOrder && !g.usedJ.includes(x.id));
  return remainingV>0 && remainingJ;
}
function kappaEditAvailable(){ return editWouldLeaveChoices('IGK'); }
function lambdaEditAvailable(){ return editWouldLeaveChoices('IGL'); }
window.otherAllele = function(){
  const locus=curLocus();
  if(locus==='IGK'||locus==='IGL') {
    const choices=activeLightChoices(locus).filter(i=>i!==S.alleleIdx);
    if(choices.length){ activateLightAllele(locus,choices[0]); scrollTopSoon(); }
    return;
  }
  if(S.alleleIdx<1){ S.alleleIdx++; S.editCount=0; S.editHistory=[]; resetJoin(); scrollTopSoon(); }
};
window.editLocus = function(){
  const locus=curLocus();
  if(locus!=='IGK' && locus!=='IGL') return;
  const V=S.sel.left, J=S.jSeg;
  if(!V || !J) return;
  const mechanism = locus==='IGK'
    ? applyKappaRearrangement(S.kappaGenome,V,J)
    : applyLambdaRearrangement(S.lambdaGenome,V,J);
  if(!mechanism) return;
  S.editHistory.push({V,J,mechanism,locus}); S.editCount++;
  const st=lightAlleleState(locus); if(st) st.editing=S.editCount;
  if(st && !lightStateHasSites(locus,S.alleleIdx)) st.active=false;
  resetJoin();
  const summary=locus==='IGK'?kappaGenomeSummary(S.kappaGenome):lambdaGenomeSummary(S.lambdaGenome);
  log(`Receptor editing: ${V.id}-${J.id} was a ${mechanism}al rearrangement. ${mechanism==='deletion' ? 'DNA between V and J was excised.' : `The intervening ${locus==='IGK'?'Vκ':'Vλ'} interval was retained by inversion and its segment order/orientations were flipped.`} ${summary}`, 'warn');
  scrollTopSoon();
};
window.chooseLight = function(locus){
  if(S.lin !== 'B') return;
  const choices=activeLightChoices(locus);
  if(!choices.length) return;
  activateLightAllele(locus,choices[0]);
  scrollTopSoon();
};
window.saveBCR = function(){
  if(!S || !S.chains || !S.chains.heavy || !S.chains.light) return;
  try{
    const k='vdj_bcr_v13'; const a=parseStoredArray(k);
    a.push({lineage:'B',heavy:S.chains.heavy,light:S.chains.light,t:Date.now()});
    storageSet(k,JSON.stringify(a.slice(-200)));
    log('Complete BCR saved locally.', 'ok');
    alert('Complete BCR saved in this browser.');
  }catch(e){ log('Could not save the BCR locally.','bad'); }
};
window.nextLocus = function(){ S.locusIdx++; S.alleleIdx = 0; S.editCount = 0; S.editHistory=[]; syncCurrentLightGenome(); resetJoin(); scrollTopSoon(); };
window.died = function(){ S.done = true; log('Rearrangement ended without a productive receptor.', 'bad'); $('resultPanel').innerHTML = `<div class="big bad">Rearrangement unsuccessful</div><div class="row"><button class="primary" data-action="start-again">New cell</button></div>`; scrollTopSoon(); };
window.restartToSetup = function(){ S=null; $('modePill').textContent=''; $('setupPanel').style.display='block'; $('lineagePanel').style.display='none'; $('stagePanel').style.display='none'; $('molPanel').style.display='none'; $('resultPanel').style.display='none'; $('cellState').textContent='No active simulation.'; $('alleleList').innerHTML=''; scrollTopSoon(); };
window.startAgain = function(){ $('resultPanel').style.display='none'; newCell(S.mode, S.lin); };

function resetJoin(){
  S.step = 0; S.sel = {}; S.ends = {}; S.dj = null; S.djJSeg = null;
  S.tdt = {L:'',R:''}; S.tdtAdded = {L:'',R:''}; S.tdtBase = {L:null,R:null}; S.endOps={L:[],R:[]};
  S.leftNT = null; S.rightNT = null; S.jSeg = null;
  S.revealed = true;
  $('resultPanel').style.display = 'none';
  renderAll();
}


// ── Synapse Workshop integration ──────────────────────────────────────────────
function updateSynapseWorkshop() {
  const sp = $('synapsePanel');
  if (!S || S.mode !== 'hard') { if (sp) sp.style.display='none'; return; }
  if (!sp) return;
  sp.style.display = 'block';

  let stepIdx = 0;
  if (S.leftNT || S.rightNT) stepIdx = 1;
  if (S.ends.L || S.ends.R) stepIdx = 2;
  if (S.ends.L && S.ends.R && (S.muUsed || (S.tdtAdded && (S.tdtAdded.L||S.tdtAdded.R)))) stepIdx = 3;

  const p = curPlan ? curPlan() : {};
  const st = p.steps && p.steps[S.step];
  const leftLabel  = st ? (st[0]==='D' ? 'D coding end' : 'V coding end') : 'Left end';
  const rightLabel = st ? (S.step===0 ? 'J coding end' : 'DJ intermediate') : 'Right end';

  const progress = renderProgress(stepIdx);
  const diagram  = renderSynapseDiagram(S.ends.L, S.ends.R, leftLabel, rightLabel);

  const Le = S.ends.L, Re = S.ends.R;
  let statusText = 'Open the hairpins below using Artemis.';
  let statusCls  = 'info';
  if (Le && Re) {
    const lBlunt = strandGaps(Le).blunt, rBlunt = strandGaps(Re).blunt;
    if (lBlunt && rBlunt) {
      statusText = '&#9889; Both ends are blunt — Ligase IV can seal the junction.';
      statusCls = 'ok';
    } else {
      const lG = endGeometry(Le), rG = endGeometry(Re);
      const ovStr = (lG.kind==='3'||rG.kind==='3') ? "3′ overhang" : "5′ overhang";
      statusText = "Coding ends carry a " + ovStr + ". Use TdT, exonuclease, or Pol \u03BC-like end-bridging.";
      statusCls = 'warn';
    }
  } else if (Le || Re) {
    statusText = 'One hairpin opened. Cut the second coding end.';
  }

  $('synapseContent').innerHTML =
    progress + diagram +
    '<div class="synapseStatus ' + statusCls + '">' + statusText + '</div>';
}

