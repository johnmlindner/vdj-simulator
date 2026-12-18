// Main application controller
// Imports biology and renders to DOM; wires up all event handlers.

import { comp, escHTML, escAttr, toStr, mkNT, translate, CODONS,
         storageGet, storageSet, parseStoredArray, parseStoredObject } from '../biology/core.js';
import { DATA, DATA_SRC, loadGermlineData } from '../biology/germline.js';
import { openHairpin, addN, tdtAllowed, free3OHAvailable,
         canFillCoding, canFillTemplate,
         fillCodingStrand, fillTemplateStrand,
         chewCodingStrand, chewTemplateStrand,
         partnerFillStep, canLigateHard, ligateJoinProducts,
         fillAndLigateGuided, guidedJunctionState,
         strandGaps, ohLen, endGeometry, overhangProfile, cloneEnd,
         junctionTerminalIndex, isWatsonPaired,
         buildSplicedCodingSequence, assess,
         endIsBlunt, ligate, ligateMC, MAX_HAIRPIN_OFFSET } from '../biology/engine.js';
import { MC_PARAMS, simulateCell, mulberry32,
         initKappaGenome, initLambdaGenome,
         kappaAvailableVIds, kappaAvailableJIds, kappaAvailableJIdsForGenome,
         lambdaAvailableVIds, lambdaAvailableJIds, lambdaAvailableJIdsForGenome,
         applyKappaRearrangement, applyLambdaRearrangement,
         kappaGenomeSummary, lambdaGenomeSummary,
         trbJAllowedForD, pool, iglCassetteForJ, renderIGLConstantPreview } from '../biology/montecarlo.js';
import { PLAN, LINEAGE, BASIC_SEGMENTS, MODE_DESC, SPACER,
         CONSTANT, IGL_JC_CASSETTES } from '../data/segments.js';
import { renderColoredLines, renderColoredText, renderEnd, renderEndLegacy,
         hairpinMetrics, tdtCutX, hairpinSVG,
         renderTranslationRows, renderDNARows, renderFullSpliced,
         renderProteinChain, wrap60, aaClassFor } from './render.js';
import { renderProgress, renderSynapseDiagram } from './synapse.js';

const $ = id => document.getElementById(id);
let S = null;

// ── Mode description ──────────────────────────────────────────────────────────
function updateModeDesc() {
  const sel = $('modeSel');
  if (sel && $('modeDesc')) $('modeDesc').innerHTML = MODE_DESC[sel.value] || '';
}

// ── App init ──────────────────────────────────────────────────────────────────
export function initApp() {
  loadGermlineData();
  const dse = $('dataSrc'); if (dse) dse.textContent = DATA_SRC;
  updateModeDesc();
  $('modeSel').addEventListener('change', updateModeDesc);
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
  $('resetStats').addEventListener('click', () => { storageRemove('vdj_stats_v24'); renderStats(); });
  $('exportBtn').addEventListener('click', exportFASTA);
  $('mcBtn').addEventListener('click', runMC);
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
  $('versionPill').textContent = 'v67';
  $('modePill').textContent = S ? `mode: ${S.mode}` : '';
  renderCellState();
  renderStage();
  renderStats();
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
function kappaAvailableJIdsForGenome(g){
  if(!g) return new Set();
  const used=g.j.filter(x=>g.usedJ.includes(x.id)).map(x=>x.genomicOrder);
  const last=used.length?Math.max(...used):-Infinity;
  return new Set(g.j.filter(x=>x.genomicOrder>last && (x.functional!==false)).map(x=>x.id));
}
function lambdaAvailableJIdsForGenome(g){
  if(!g) return new Set();
  const used=g.j.filter(x=>g.usedJ.includes(x.id)).map(x=>x.genomicOrder);
  const last=used.length?Math.max(...used):-Infinity;
  return new Set(g.j.filter(x=>x.genomicOrder>last && x.functional!==false).map(x=>x.id));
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
      + hairpinSVG(leftNT,'right',Le?Le.cut:null,'cutL') + `</div>`;
    html += `<div class="hairpinCell"><div class="hint">Right coding end &mdash; click directly on the hairpin to choose an Artemis opening (maximum &plusmn;4 nt)</div>`
      + hairpinSVG(rightNT,'left',Re?Re.cut:null,'cutR') + `</div></div>`;
    if(Le&&Re){
      const leftHP=hairpinMetrics(leftNT,'right'),rightHP=hairpinMetrics(rightNT,'left');
      const leftCutX=tdtCutX(leftNT,'right',Le.cut),rightCutX=tdtCutX(rightNT,'left',Re.cut);
      html += `<div class="tdtGrid">`;
      const basicTdTButtons = (key,e) => {
        if(!free3OHAvailable(e)) return `<span class="hint bad">free 3'- OH unavailable</span>`;
        return `<span class="tdtBaseGroup" role="group" aria-label="Add N nucleotide at ${key==='L'?'left':'right'} coding end">`+
          ['A','G','C','T'].map(base => `<button type="button" class="tdtBase" onclick="addTdTBase('${key}','${base}')" aria-label="Add ${base} N nucleotide with TdT">${base}</button>`).join('')+
          `</span>`;
      };
      html += `<div class="tdtCell"><div class="tdtTrack" style="width:${leftHP.w}px"><div class="tdtEntry" style="left:${leftCutX}px"><span>Add N with TdT</span>${basicTdTButtons('L',Le)}</div></div></div>`;
      html += `<div class="tdtCell"><div class="tdtTrack" style="width:${rightHP.w}px"><div class="tdtEntry" style="left:${rightCutX}px"><span>Add N with TdT</span>${basicTdTButtons('R',Re)}</div></div></div></div><div class="hint">Click A, G, C, or T to add one nontemplated nucleotide at a time. Buttons are disabled when the coding end has no accessible 3'-OH.</div>`;
      html += `<div class="row" style="margin-top:10px"><button type="button" class="primary" onclick="doLigate()">Fill in &amp; ligate</button></div>`;
    }
  } else {
    html += `<div class="hint"><b>Open hairpin with Artemis</b> &mdash; click a hairpin or a cleavage boundary between bases. In Hard mode, 3′ overhangs can also be resolved by partner/end-bridging synthesis; chewing is only one possible NHEJ pathway.</div>`;
    html += `<div class="hairpinGrid">`;
    html += `<div class="hairpinCell"><div class="hint">Left coding end</div>${hairpinSVG(leftNT,'right',Le?Le.cut:null,'cutL')}</div>`;
    html += `<div class="hairpinCell"><div class="hint">Right coding end</div>${hairpinSVG(rightNT,'left',Re?Re.cut:null,'cutR')}</div></div>`;

    function actionPanel(key,e,label){
      if(!e) return `<div class="endActions"><h4>${label}</h4><div class="actionStatus">Open the hairpin with Artemis first.</div></div>`;
      const st=actionState(e), g=st.g;
      const ntArr=key==='L'?leftNT:rightNT, hpSide=key==='L'?'right':'left';
      const hp=hairpinMetrics(ntArr,hpSide), cutX=tdtCutX(ntArr,hpSide,e.cut);
      const tdtButtons = ['A','G','C','T'].map(base =>
        `<button type="button" class="tdtBase" onclick="addTdTBase('${key}','${base}')" ${st.tdt && !S.muUsed?'':'disabled'} aria-label="Add ${base} N nucleotide with TdT">${base}</button>`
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
        `<button onclick="fillCoding('${key}')" ${dis(fillC)}>Fill in coding strand</button>`+
        `<button onclick="fillTemplate('${key}')" ${dis(fillT)}>Fill in template strand</button>`+
        `<button onclick="chewCoding('${key}')" ${dis(canChewC)}>Exonuclease activity (chew back) coding strand</button>`+
        `<button onclick="chewTemplate('${key}')" ${dis(canChewT)}>Exonuclease activity (chew back) template strand</button>`+
        `</div><div class="actionRow" style="margin-top:10px">${partnerFill ? `<button class="primary" onclick="fillPartner()">Pol μ-like end-bridging fill — complete junction</button>` : (locked ? `<button disabled>Pol μ-like end-bridging completed</button>` : `<button disabled>Pol μ-like end-bridging unavailable</button>`)}</div><div class="actionStatus">${locked ? 'End processing is complete. The double-stranded junction is ready for ligation.' : (Array.isArray(status)?status.join(' '):status)}</div></div>`;
    }
    html += `<div class="hairpinGrid" style="margin-top:10px">`;
    html += `<div class="hairpinCell">${actionPanel('L',Le,'Left coding end')}</div>`;
    html += `<div class="hairpinCell">${actionPanel('R',Re,'Right coding end')}</div></div>`;
    if(Le&&Re){
      const ligOK=canLigateHard(Le,Re);
      html += `<div class="row" style="margin-top:10px"><button type="button" class="primary" onclick="doLigate()" ${ligOK?'':'disabled'}>Ligate with XRCC4-DNA Ligase IV</button></div>`;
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
  const arr = pool(group, S.mode);
  let h = `<div class="hint">${title}${S.mode === 'basic' ? ' — defined segment set' : ''}</div><div class="picker">`;
  arr.forEach((r, i) => {
    const ps = (r.func || 'F') === 'P' ? ' pseudo' : '';
    const selected = S.sel[slot] && !S.sel[slot].fixed && S.sel[slot].id === r.id;
    h += `<div class="seg${ps}${selected ? ' sel' : ''}" onclick="pickSeg('${slot}','${group}',${i})">`
       + `<span class="nm">${escHTML(segLabel(r, i))}</span>`
       + `<span class="fn">${r.func || 'F'}</span></div>`;
  });
  return h + `</div>`;
}

window.pickSeg = function(slot, group, i){
  const r = pool(group, S.mode)[i];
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
      saveReceptor(S.lin, S.chains.heavy, S.chains.light);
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
function wrap60(s){
  const out=[];
  for(let i=0;i<s.length;i+=60) out.push(s.slice(i,i+60));
  return out.join('\n');
}
function aaClassFor(mol, start){
  const srcs=[...new Set(mol.slice(start,start+3).map(n=>n.src))];
  return srcs.length===1 && ['V','D','J'].includes(srcs[0]) ? 'aa'+srcs[0] : '';
}
function renderTranslationRows(mol){
  let h='';
  for(let rowStart=0; rowStart<mol.length; rowStart+=60){
    const row=mol.slice(rowStart,rowStart+60);
    const dna=[];
    const aa=[];
    for(let i=0;i<row.length;i+=3){
      const nts=row.slice(i,i+3);
      dna.push(`<span class="codon">${nts.map(n=>`<span class="b${n.src}">${n.b}</span>`).join('')}</span>`);
      if(nts.length===3){
        const c=toStr(nts), a=CODONS[c]||'X', cls=aaClassFor(mol,rowStart+i);
        aa.push(`<span class="codon ${cls} ${a==='*'?'aaStop':''}">${a}</span>`);
      } else aa.push(`<span class="codon"></span>`);
    }
    h += `<div class="dna codonRow"><b>${String(rowStart+1).padStart(4,' ')} DNA </b>${dna.join(' ')}</div>`;
    h += `<div class="dna codonRow"><b>${String(Math.floor(rowStart/3)+1).padStart(4,' ')} AA  </b>${aa.join(' ')}</div>`;
  }
  return h;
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
function renderProteinChain(res){
  const variable = res.variableAA || translate(toStr(res.mol || [])).aa.join('');
  const constant = res.constant && res.constant.aa ? res.constant.aa : '';
  const aa = variable + constant;
  if(!aa) return '';
  let h = '<div class="hint" style="margin-top:10px"><b>Complete protein chain</b></div>';
  for(let i=0;i<aa.length;i+=60){
    const row=aa.slice(i,i+60);
    h += '<div class="dna codonRow"><b>'+String(i+1).padStart(4,' ')+' AA  </b>' +
      [...row].map((a,j)=>{
        const pos=i+j;
        const isC=pos>=variable.length;
        return `<span class="codon ${isC?'aaC':''} ${a==='*'?'aaStop':''}">${a}</span>`;
      }).join(' ') + '</div>';
  }
  return h;
}
function renderDNARows(mol){
  let h='';
  for(let rowStart=0; rowStart<mol.length; rowStart+=60){
    const row=mol.slice(rowStart,rowStart+60), dna=[];
    for(let i=0;i<row.length;i+=3){
      const nts=row.slice(i,i+3);
      dna.push(`<span class="codon">${nts.map(n=>`<span class="b${n.src}">${n.b}</span>`).join('')}</span>`);
    }
    h += `<div class="dna codonRow"><b>${String(rowStart+1).padStart(4,' ')} DNA </b>${dna.join(' ')}</div>`;
  }
  return h;
}
function renderFullSpliced(res){
  /* Every supported receptor now uses a nucleotide-level constant model.
     The renderer therefore treats TCRs exactly like BCRs: DNA and its
     translation are rendered from the same stored molecular sequence. */
  if(!res.fullMol) return renderTranslationRows(res.mol || []);
  const mol=res.fullMol;
  let h='';
  for(let rowStart=0;rowStart<mol.length;rowStart+=60){
    const row=mol.slice(rowStart,rowStart+60), dna=[], aa=[];
    for(let i=0;i<row.length;i+=3){
      const nts=row.slice(i,i+3);
      dna.push(`<span class="codon">${nts.map(n=>`<span class="b${n.src}">${n.b}</span>`).join('')}</span>`);
      if(nts.length===3){
        const c=toStr(nts), a=CODONS[c]||'X';
        const srcs=[...new Set(nts.map(n=>n.src))];
        const cls=srcs.length===1 && ['V','D','J','C'].includes(srcs[0]) ? 'aa'+srcs[0] : '';
        aa.push(`<span class="codon ${cls} ${a==='*'?'aaStop':''}">${a}</span>`);
      } else aa.push(`<span class="codon"></span>`);
    }
    h += `<div class="dna codonRow"><b>${String(rowStart+1).padStart(4,' ')} DNA </b>${dna.join(' ')}</div>`;
    h += `<div class="dna codonRow"><b>${String(Math.floor(rowStart/3)+1).padStart(4,' ')} AA  </b>${aa.join(' ')}</div>`;
  }
  return h;
}
function showResult(res){
  $('resultPanel').style.display='block';
  let h=`<div class="big ${res.ok?'ok':'bad'}">${res.ok?'✓ Functional':'✕ Non-functional'}</div>`+
    `<div class="hint">${escHTML(res.reason)}</div>`+
    (res.jStart!=null ? `<div class="hint">J segment: nt ${res.jStart+1}–${res.jEnd}.`+(res.junctionCodon?` J-C splice codon: <b>${escHTML(res.junctionCodon)}</b> → <b>${escHTML(res.junctionAA)}</b>.`:'')+`</div>`:'')+
    renderFullSpliced(res);
  if(res.ok && res.fullSeq){
    h += `<div class="fasta" style="margin-top:10px"><b>Copyable chain coding sequence</b><div class="hint">Actual rearranged variable + constant-region nucleotide sequence used by the engine. Wrapped at 60 nt.</div>`+
      `<textarea id="copySeq" readonly>${escHTML(wrap60(res.fullSeq))}</textarea>`+
      `<div class="row" style="margin-top:6px"><button onclick="copySequence('copySeq')">Copy sequence</button></div></div>`;
  }
  const p=curPlan(), L=LINEAGE[S.lin];
  if(res.ok){
    /* Basic mode intentionally ends after the heavy-chain demonstration.
       Do not expose the full B-cell light-chain decision tree here: Basic is
       a teaching restart workflow, not the allele-tracking pathway used by
       Easy/Hard. */
    if(S.mode === 'basic') {
      h += `<div class="row"><button class="primary" onclick="startAgain()">Restart Basic mode</button></div>`;
    } else if(S.chains.heavy && S.chains.light){
      const pairName = S.lin==='B' ? 'B-cell receptor' : (S.lin==='ab' ? 'αβ T-cell receptor' : 'γδ T-cell receptor');
      h += `<div class="big ok" style="margin-top:14px;font-size:20px">🎉 You made a complete ${pairName}!</div>`+
           `<div class="hint">Paired chains ${escHTML(S.chains.heavy.id)} + ${escHTML(S.chains.light.id)} define lymphocyte ${escHTML(S.cellId)}.</div>`+
           `<div class="row"><button class="primary" onclick="startAgain()">Make another cell</button></div>`;
    } else if(S.lin === 'B' && curLocus() === 'IGH'){
      const k=activeLightChoices('IGK'), l=activeLightChoices('IGL');
      h += `<div class="big ok" style="margin-top:14px;font-size:20px">Heavy chain complete!</div>`+
           `<div class="hint">Choose an active light-chain locus. Only alleles that still have usable V/J-C recombination sites are offered.</div>`+
           `<div class="row">${k.length?`<button class="primary" onclick="chooseLight('IGK')">Try Igκ</button>`:''}${l.length?`<button class="primary" onclick="chooseLight('IGL')">Try Igλ</button>`:''}</div>`;
    } else if(S.lin === 'B' && (curLocus() === 'IGK' || curLocus() === 'IGL')){
      const locus=curLocus(), other=locus==='IGK'?'IGL':'IGK';
      const otherChoices=activeLightChoices(other);
      h += `<div class="big ok" style="margin-top:14px;font-size:20px">Light chain complete!</div>`+
           `<div class="hint">Productive ${locus==='IGK'?'κ':'λ'} chain generated. The B-cell receptor is now complete.</div>`+
           `<div class="row"><button class="primary" onclick="saveBCR()">Save complete BCR</button><button onclick="startAgain()">New cell</button></div>`;
    } else {
      const next=(S.mode==='basic')?null:L.loci[S.locusIdx+1];
      h += next ? `<div class="row"><button class="primary" onclick="nextLocus()">Proceed to ${escHTML(L.label[next])}</button></div>` : `<div class="row"><button class="primary" onclick="startAgain()">New cell</button></div>`;
    }
  } else {
    if(S.mode === 'basic') {
      h += `<div class="row"><button class="primary" onclick="startAgain()">Restart Basic mode</button></div>`;
    } else if(S.lin === 'B' && (curLocus()==='IGK'||curLocus()==='IGL')) {
      const locus=curLocus(), other=locus==='IGK'?'IGL':'IGK';
      const st=lightAlleleState(locus), currentActive=lightStateHasSites(locus,S.alleleIdx);
      const editAvail=currentActive && ((locus==='IGK'&&kappaEditAvailable()) || (locus==='IGL'&&lambdaEditAvailable()));
      const otherAlleles=activeLightChoices(locus).filter(i=>i!==S.alleleIdx);
      const otherLocus=activeLightChoices(other);
      h += `<div class="hint"><b>Recombination failed.</b> Follow the remaining active options; exhausted alleles/loci are not offered again.</div>`;
      h += `<div class="row next-actions" style="gap:8px;flex-wrap:wrap;align-items:center">`;
      if(editAvail) h += `<button onclick="editLocus()">Receptor editing: use remaining RSSs</button>`;
      if(otherAlleles.length) h += `<button onclick="otherAllele()">Try ${locus==='IGK'?'the other κ allele':'the other λ allele'}</button>`;
      if(otherLocus.length) h += `<button onclick="chooseLight('${other}')">Try Ig${other==='IGK'?'κ':'λ'}</button>`;
      if(!editAvail && !otherAlleles.length && !otherLocus.length) h += `<button class="danger" onclick="died()">Kill cell — no active rearrangements remain</button>`;
      h += `</div>`;
      if(locus==='IGK'&&S.kappaGenome) h += `<div class="hint" style="margin-top:8px">${escHTML(kappaGenomeSummary())}</div>`;
      if(locus==='IGL'&&S.lambdaGenome) h += `<div class="hint" style="margin-top:8px">${escHTML(lambdaGenomeSummary())}</div>`;
    } else {
      const otherAvail = S.alleleIdx < 1;
      const nl = L.loci[S.locusIdx+1];
      const nextAvail = S.alleleIdx>=1 && nl && S.locusIdx>0 && S.lin!=='B';
      h += `<div class="row next-actions" style="gap:8px;flex-wrap:wrap;align-items:center">`;
      if(otherAvail) h += `<button onclick="otherAllele()">Try the other allele</button>`;
      if(nextAvail) h += `<button onclick="nextLocus()">Switch to ${escHTML(L.label[nl])}</button>`;
      if(!otherAvail && !nextAvail) h += `<button class="danger" onclick="died()">Kill cell — no active rearrangements remain</button>`;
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
  const mechanism = locus==='IGK' ? (S.kappaGenome && applyKappaRearrangement(V,J)) : (S.lambdaGenome && applyLambdaRearrangement(V,J));
  if(!mechanism) return;
  S.editHistory.push({V,J,mechanism,locus}); S.editCount++;
  const st=lightAlleleState(locus); if(st) st.editing=S.editCount;
  if(st && !lightStateHasSites(locus,S.alleleIdx)) st.active=false;
  resetJoin();
  const summary=locus==='IGK'?kappaGenomeSummary():lambdaGenomeSummary();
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
window.died = function(){ S.done = true; log('Rearrangement ended without a productive receptor.', 'bad'); $('resultPanel').innerHTML = `<div class="big bad">Rearrangement unsuccessful</div><div class="row"><button class="primary" onclick="startAgain()">New cell</button></div>`; scrollTopSoon(); };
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


/* ---------- statistics / saved chains ---------- */
const SKEY = 'vdj_stats_v24';
const XKEY = 'vdj_success_v24';
const RKEY = 'vdj_receptors_v24';

// ── STATISTICS ───────────────────────────────────────────────────
function getStats(){ return parseStoredObject(SKEY); }
function getSavedChains(){ return parseStoredArray(XKEY).filter(c => c && typeof c==='object' && typeof c.id==='string' && typeof c.seq==='string'); }
function getSavedReceptors(){ return parseStoredArray(RKEY).filter(r => r && typeof r==='object' && typeof r.id==='string'); }
function bumpStats(lin,locus,ok){
  const s=getStats(); s[lin]=s[lin]||{cells:0,chains:{}};
  s[lin].chains[locus]=s[lin].chains[locus]||{n:0,ok:0};
  s[lin].chains[locus].n++; if(ok) s[lin].chains[locus].ok++;
  storageSet(SKEY,JSON.stringify(s)); renderStats();
}
function bumpCellStarted(lin){
  const s=getStats(); s[lin]=s[lin]||{started:0,cells:0,chains:{}}; s[lin].started=(s[lin].started||0)+1;
  storageSet(SKEY,JSON.stringify(s));
}
function bumpCellSuccess(lin){
  const s=getStats(); s[lin]=s[lin]||{cells:0,chains:{}}; s[lin].cells=(s[lin].cells||0)+1;
  storageSet(SKEY,JSON.stringify(s)); renderStats();
}
function saveSuccess(chain){
  try { const a=getSavedChains(); a.push(chain); storageSet(XKEY,JSON.stringify(a.slice(-1000))); } catch(e){}
}
function saveReceptor(lin,a,b){
  try {
    const arr=getSavedReceptors();
    if(arr.some(x=>x.cellId===S.cellId)) return;
    arr.push({id:S.cellId,lineage:lin,heavyId:a.id,lightId:b.id,heavy:a.id,light:b.id,t:Date.now()});
    storageSet(RKEY,JSON.stringify(arr.slice(-500)));
  } catch(e){}
}
function renderStats(){
  const s=getStats();
  const nonNegInt = v => {
    const n=Number(v);
    return Number.isFinite(n) && n>=0 ? Math.floor(n) : 0;
  };
  let h='<table><tr><th>Lineage / chain</th><th>Joins</th><th>Functional</th><th>Rate</th></tr>';
  Object.keys(LINEAGE).forEach(k=>{
    const r=s[k] && typeof s[k]==='object' ? s[k] : {cells:0,started:0,chains:{}};
    const started=nonNegInt(r.started), complete=nonNegInt(r.cells);
    h+=`<tr><td><b>${escHTML(LINEAGE[k].name)}</b></td><td colspan=2>complete cells: <b>${complete}</b> / cells started: <b>${started}</b></td><td>${started?(100*complete/started).toFixed(1)+'%':'&mdash;'}</td></tr>`;
    LINEAGE[k].loci.forEach(loc=>{
      const q=r.chains && typeof r.chains==='object' && r.chains[loc] && typeof r.chains[loc]==='object' ? r.chains[loc] : {n:0,ok:0};
      const n=nonNegInt(q.n), ok=Math.min(n,nonNegInt(q.ok));
      h+=`<tr><td>&nbsp;&nbsp;${escHTML(LINEAGE[k].label[loc]||loc)}</td><td>${n}</td><td>${ok}</td><td>${n?(100*ok/n).toFixed(1)+'%':'&mdash;'}</td></tr>`;
    });
  });
  const totals=Object.keys(LINEAGE).reduce((a,k)=>{
    const r=s[k] && typeof s[k]==='object' ? s[k] : {};
    return {started:a.started+nonNegInt(r.started),complete:a.complete+nonNegInt(r.cells)};
  },{started:0,complete:0});
  h+=`<tr><td><b>All lineages</b></td><td colspan=2>complete cells: <b>${totals.complete}</b> / cells started: <b>${totals.started}</b></td><td>${totals.started?(100*totals.complete/totals.started).toFixed(1)+'%':'&mdash;'}</td></tr>`;
  const chains=getSavedChains(), recs=getSavedReceptors();
  h+='</table><div class="hint" style="margin-top:8px">Saved productive chains: <b>'+chains.length+'</b> &nbsp; Complete receptors: <b>'+recs.length+'</b></div>';
  if(chains.length){ h+='<div class="fasta" style="margin-top:8px"><b>Saved productive chains</b>'; chains.slice(-12).reverse().forEach(c=>{h+=`<div class="hint mono">${escHTML(c.id)} &mdash; ${escHTML(c.locus)}</div>`;}); h+='</div>'; }
  $('statsBody').innerHTML=h;
}
$('resetStats').onclick=()=>{ storageRemove(SKEY); storageRemove(XKEY); storageRemove(RKEY); renderStats(); };
$('exportBtn').onclick=()=>{
  const chains=getSavedChains(), recs=getSavedReceptors(), byId=Object.fromEntries(chains.map(c=>[c.id,c]));
  const out=[];
  chains.forEach(c=>{ out.push(`>${c.id}|cell=${c.cellId}|lineage=${c.lineage}|locus=${c.locus}|role=${c.role}|V=${c.V||''}|J=${c.J||''}`); out.push(wrap60(c.seq)); });
  recs.forEach(r=>{
    const a=byId[r.heavyId], b=byId[r.lightId];
    if(a) { out.push(`>${r.id}|lineage=${r.lineage}|receptor_chain=${a.id}|role=${a.role}`); out.push(wrap60(a.seq)); }
    if(b) { out.push(`>${r.id}|lineage=${r.lineage}|receptor_chain=${b.id}|role=${b.role}`); out.push(wrap60(b.seq)); }
  });
  const blob=new Blob([out.join('\n')+'\n'],{type:'text/plain'}); const url=URL.createObjectURL(blob); const a=document.createElement('a'); a.href=url; a.download='vdj_recombined_chains.fasta'; a.click(); setTimeout(()=>URL.revokeObjectURL(url),1000);
};
/* ---------- Monte Carlo ---------- */

// ── MC DETAIL RENDERERS ───────────────────────────────────────────
function renderMCHistory(){
  const h=$('mcHistory'); if(!h) return;
  if(!mcRunHistory.length){ h.innerHTML=''; return; }
  h.innerHTML='<div class="hint" style="margin-top:14px;margin-bottom:6px"><b>Monte Carlo simulation history</b></div>'+
    mcRunHistory.map((r,idx)=>`<div class="mc-history-item" style="border-top:1px solid var(--border,#aaa);padding:8px 0">
      <div><b>Run ${idx+1}</b> — ${escHTML(r.lineageName)}, ${Number(r.n).toLocaleString()} cells, seed ${Number(r.seed)}</div>
      <div class="hint">Complete cells: <b>${r.complete}</b> (${(100*r.complete/r.n).toFixed(1)}%) · First chain: ${r.firstOK}/${r.n} · Second chain: ${r.secondOK}/${r.n}</div>
      <a class="buttonlike" href="${escAttr(r.url)}" download="${escAttr(r.filename)}">Download FASTA — ${Number(r.complete)} complete receptor pairs</a>
    </div>`).join('');
} 
function mcChain(locus, res, cellNo){
  if(!res || !res.ok) return null;
  return {id:`MC-${String(cellNo).padStart(6,'0')}-${locus}`, locus,
    role:chainRoleForLocus(locus), seq:res.fullSeq || res.seq || '',
    aa:res.fullAA || res.variableAA || '', V:res.V || '', J:res.J || '',
    C:res.constant && res.constant.gene || ''};
}
function chainRoleForLocus(locus){
  return locus==='IGH'?'heavy':locus==='IGK'?'kappa':locus==='IGL'?'lambda':
    locus==='TRB'?'beta':locus==='TRA'?'alpha':locus==='TRD'?'delta':'gamma';
}
function simulateCellDetailed(lin, rng, mode, cellNo){
  const L=LINEAGE[lin], tdt=true;
  const first=L.loci[0];
  let firstRes=null, firstChain=null;
  for(let a=0;a<2 && !(firstRes&&firstRes.ok);a++){
    const r=simulateLocus(first,rng,mode,tdt);
    if(r.ok){ firstRes=r; firstChain=mcChain(first,r,cellNo); }
  }
  const out={cellNo, firstLocus:first, firstAttempted:true, firstProductive:!!firstRes,
    secondLocus:null, secondProductive:false, complete:false, failure:null,
    chain1:firstChain, chain2:null};
  if(!firstRes){ out.failure='first-chain failure'; return out; }
  if(lin==='B'){
    /* Use the same stochastic light-chain strategy as the engine-level
       Monte Carlo model: initial κ/λ choice, κ editing/allelic switching,
       and λ/κ fallback probabilities.  The previous detailed-reporting path
       bypassed this function and therefore always tried κ first. */
    const light=simulateBLight(rng,mode);
    if(light && light.ok){
      out.secondLocus=light.locus;
      out.secondProductive=true;
      out.chain2=mcChain(light.locus,light.res,cellNo);
    }
  } else {
    const second=L.loci[1];
    out.secondLocus=second;
    for(let a=0;a<2 && !out.secondProductive;a++){
      const r=simulateLocus(second,rng,mode,tdt);
      if(r.ok){ out.secondProductive=true; out.chain2=mcChain(second,r,cellNo); }
    }
  }
  out.complete=!!(out.firstProductive && out.secondProductive && out.chain1 && out.chain2);
  if(!out.complete) out.failure='second-chain failure';
  return out;
}
function buildMCFasta(results, lin){
  const out=[];
  results.filter(x=>x.complete).forEach(x=>{
    const pairId=`MC-${String(x.cellNo).padStart(6,'0')}`;
    [x.chain1,x.chain2].forEach(c=>{
      out.push(`>${pairId}|lineage=${lin}|receptor_chain=${c.role}|locus=${c.locus}|V=${c.V||''}|J=${c.J||''}`);
      out.push(wrap60(c.seq));
    });
  });
  return out.join('\n') + (out.length?'\n':'');
}
$('mcBtn').onclick = () => {
  const requestedLin=$('mcLin').value, lin=LINEAGE[requestedLin] ? requestedLin : 'B';
  const n=Math.min(200000,Math.max(100,parseInt($('mcN').value,10)||1000));
  const seed = (window.crypto && crypto.getRandomValues) ? (() => { const a = new Uint32Array(1); crypto.getRandomValues(a); return a[0]; })() : ((Date.now() ^ Math.floor(performance.now()*1000)) >>> 0);
  const rng=mulberry32(seed), results=[];
  let firstOK=0, secondOK=0, complete=0, i=0;
  const btn=$('mcBtn'), progress=$('mcProgress'), bar=$('mcProgressBar'), ptxt=$('mcProgressText'), out=$('mcOut');
  btn.disabled=true; $('mcLin').disabled=true; $('mcN').disabled=true;
  progress.style.display='block'; out.innerHTML=''; bar.style.width='0%';
  ptxt.textContent=`Running 0 / ${n} cells (0.0%)`;
  const BATCH=10;
  const step=()=>{
    try{
      const end=Math.min(n,i+BATCH);
      for(;i<end;i++){
        const cellNo=i+1;
        const r=simulateCellDetailed(lin,rng,'hard',cellNo); results.push(r);
        if(r.firstProductive) firstOK++;
        if(r.secondProductive) secondOK++;
        if(r.complete) complete++;
      }
    }catch(err){
      progress.style.display='block';
      bar.style.width=(100*i/n).toFixed(2)+'%';
      ptxt.textContent=`Simulation stopped at ${i.toLocaleString()} / ${n.toLocaleString()} cells`;
      out.innerHTML=`<div class="hint"><b>Monte Carlo error:</b> ${escHTML(String(err && err.message ? err.message : err))}</div>`;
      btn.disabled=false; $('mcLin').disabled=false; $('mcN').disabled=false;
      console.error(err);
      return;
    }
    const pct=(100*i/n);
    bar.style.width=pct.toFixed(2)+'%';
    ptxt.textContent=`Running ${i.toLocaleString()} / ${n.toLocaleString()} cells (${pct.toFixed(1)}%)`;
    if(i<n){ requestAnimationFrame(step); return; }
    const firstFail=n-firstOK, secondFail=firstOK-secondOK;
    const fasta=buildMCFasta(results,lin);
    mcDownloadUrl=URL.createObjectURL(new Blob([fasta],{type:'text/plain'}));
    const pairCount=results.filter(x=>x.complete).length;
    const runRecord={
      lineage:lin,
      lineageName:LINEAGE[lin].name,
      n,
      seed,
      firstOK,
      secondOK,
      complete:pairCount,
      url:mcDownloadUrl,
      filename:`vdj_monte_carlo_run_${mcRunHistory.length+1}_${lin}_pairs.fasta`
    };
    mcRunHistory.push(runRecord);
    while(mcRunHistory.length>20){ const old=mcRunHistory.shift(); if(old && old.url) URL.revokeObjectURL(old.url); }
    bar.style.width='100%'; ptxt.textContent=`Completed ${n.toLocaleString()} / ${n.toLocaleString()} cells (100.0%)`;
    out.innerHTML = `<div class="hint" style="margin-bottom:8px"><b>Monte Carlo results</b> — ${LINEAGE[lin].name}, n = ${n.toLocaleString()} cells, random seed ${seed}.</div>`
      + `<table><tr><th>Outcome</th><th>Cells</th><th>Rate</th></tr>`
      + `<tr><td>${LINEAGE[lin].loci[0]} productive</td><td>${firstOK}</td><td>${(100*firstOK/n).toFixed(1)}%</td></tr>`
      + `<tr><td>${LINEAGE[lin].loci[0]} non-productive / both alleles failed</td><td>${firstFail}</td><td>${(100*firstFail/n).toFixed(1)}%</td></tr>`
      + `<tr><td>Second-chain productive</td><td>${secondOK}</td><td>${(100*secondOK/n).toFixed(1)}%</td></tr>`
      + `<tr><td>Second-chain failure after productive first chain</td><td>${secondFail}</td><td>${(100*secondFail/n).toFixed(1)}%</td></tr>`
      + `<tr><td><b>Complete cells / receptor pairs</b></td><td><b>${complete}</b></td><td><b>${(100*complete/n).toFixed(1)}%</b></td></tr></table>`
      + `<div class="hint" style="margin-top:8px">The FASTA contains both successfully recombined chains for every complete cell. The shared cell identifier links the two sequences into a receptor pair.</div>`
      + (pairCount ? `<a class="buttonlike" href="${mcDownloadUrl}" download="${runRecord.filename}">Download FASTA of ${pairCount} complete receptor pairs</a>` : `<div class="hint">No complete receptor pairs were produced, so there is no FASTA file to download.</div>`);
    renderMCHistory();
    btn.disabled=false; $('mcLin').disabled=false; $('mcN').disabled=false;
  };
  requestAnimationFrame(step);
};

/* ---------- boot ---------- */
loadGermline();
annotateLightLocusMetadata();
$('dataSrc').innerHTML = `Germline and reference sequences: <b>${escHTML(DATA_SRC)}</b>. Human immunoglobulin and T-cell receptor reference annotations are maintained separately from the rearrangement engine.`;
$('modeSel').onchange = e => { $('modeDesc').textContent = MODE_DESC[e.target.value]; };
$('modeDesc').textContent = MODE_DESC.basic;
$('startBtn').onclick = () => {
  const m = $('modeSel').value;
  $('setupPanel').style.display = 'none';
  if(m === 'basic'){ $('lineagePanel').style.display = 'none'; newCell(m, 'B'); }
  else $('lineagePanel').style.display = 'block';
  S = S || null;
  window._mode = m;
};
document.querySelectorAll('[data-lin]').forEach(b => {
  b.onclick = () => { $('lineagePanel').style.display = 'none'; newCell(window._mode || 'hard', b.dataset.lin); };
});
renderStats();

/* ---------- IGL J-C cassette model: GRCh38 reference haplotype ----------
   The GRCh38 reference IGL locus contains seven J-C cassettes. IMGT shows
   IGLC1/2/3/7 as functional in this reference haplotype; IGLC4/5/6 are
   non-functional. Each J is therefore permanently paired with its adjacent C.
   We keep that pairing as biological data rather than UI logic.

   Reference choice: GRCh38.p14. Current population studies demonstrate
   substantial IGL haplotype/C3 copy-number diversity and do not establish a
   single universally most-frequent complete haplotype, so GRCh38 is used as
   the canonical reference rather than claiming it is the modal haplotype.
*/
const IGL_JC_CASSETTES = [
  {j:'IGLJ1', c:'IGLC1', cAllele:'IGLC1*02', cAccession:'X51755', functional:true, genomicOrder:1, orientation:'direct'},
  {j:'IGLJ2', c:'IGLC2', cAllele:'IGLC2*01', cAccession:'J00253', functional:true, genomicOrder:2, orientation:'direct'},
  {j:'IGLJ3', c:'IGLC3', cAllele:'IGLC3*03', cAccession:'X06876', functional:true, genomicOrder:3, orientation:'direct'},
  {j:'IGLJ4', c:'IGLC4', cAllele:'IGLC4*01', cAccession:'J03009', functional:false, genomicOrder:4, orientation:'direct'},
  {j:'IGLJ5', c:'IGLC5', cAllele:'IGLC5*01', cAccession:'J03010', functional:false, genomicOrder:5, orientation:'direct'},
  {j:'IGLJ6', c:'IGLC6', cAllele:'IGLC6*01', cAccession:'J03011', functional:false, genomicOrder:6, orientation:'direct'},
  {j:'IGLJ7', c:'IGLC7', cAllele:'IGLC7*01', cAccession:'X51755', functional:true, genomicOrder:7, orientation:'direct'}
];
const IGL_JC_BY_J = Object.fromEntries(IGL_JC_CASSETTES.map(x=>[x.j,x]));
const IGL_JC_BY_C = Object.fromEntries(IGL_JC_CASSETTES.map(x=>[x.c,x]));

/* Reference-haplotype mature C-domain coding sequences. For the server-bound
   engine, keep these separate from genomic C-REGION records and splice metadata.
   These strings are the coding sequence that belongs in the exported mature
   receptor after J/C RNA splicing. */
const IGL_C_MODELS = {
  // These are mature coding sequences including the splice-derived first Gly codon.
  // For the genomic C-REGION model, the first 3 nt (GGT) are represented as the
  // J-derived G + genomic C-region GT at the splice junction.

  IGLC1:{id:'IGLC1*02',gene:'IGLC1',accession:'X51755',seq:'GGTCAGCCCAAGGCCAACCCCACTGTCACTCTGTTCCCGCCCTCCTCTGAGGAGCTCCAAGCCAACAAGGCCACACTAGTGTGTCTGATCAGTGACTTCTACCCGGGAGCTGTGACAGTGGCCTGGAAGGCAGATGGCAGCCCCGTCAAGGCGGGAGTGGAGACCACCAAACCCTCCAAACAGAGCAACAACAAGTACGCGGCCAGCAGCTACCTGAGCCTGACGCCCGAGCAGTGGAAGTCCCACAGAAGCTACAGCTGCCAGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTACAGAATGTTCATAG',functional:true},
  IGLC2:{id:'IGLC2*01',gene:'IGLC2',accession:'J00253',seq:'GGTCAGCCCAAGGCTGCCCCCTCGGTCACTCTGTTCCCGCCCTCCTCTGAGGAGCTTCAAGCCAACAAGGCCACACTGGTGTGTCTCATAAGTGACTTCTACCCGGGAGCCGTGACAGTGGCTTGGAAAGCAGATAGCAGCCCCGTCAAGGCGGGAGTGGAGACCACCACACCCTCCAAACAAAGCAACAACAAGTACGCGGCCAGCAGCTATCTGAGCCTGACGCCTGAGCAGTGGAAGTCCCACAGAAGCTACAGCTGCCAGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTACAGAATGTTCATAG',functional:true},
  IGLC3:{id:'IGLC3*03',gene:'IGLC3',accession:'X06876',seq:'GGTCAGCCCAAGGCTGCCCCCTCGGTCACTCTGTTCCCACCCTCCTCTGAGGAGCTTCAAGCCAACAAGGCCACACTGGTGTGTCTCATAAGTGACTTCTACCCGGGAGCCGTGACAGTGGCCTGGAAGGCAGATAGCAGCCCCGTCAAGGCGGGAGTGGAGACCACCACACCCTCCAAACAAAGCAACAACAAGTACGCGGCCAGCAGCTACCTGAGCCTGACGCCTGAGCAGTGGAAGTCCCACAAAAGCTACAGCTGCCAGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTACAGAATGTTCA',functional:true},
  IGLC4:{id:'IGLC4*01',gene:'IGLC4',accession:'J03009',seq:null,functional:false},
  IGLC5:{id:'IGLC5*01',gene:'IGLC5',accession:'J03010',seq:null,functional:false},
  IGLC6:{id:'IGLC6*01',gene:'IGLC6',accession:'J03011',seq:null,functional:false},
  IGLC7:{id:'IGLC7*01',gene:'IGLC7',accession:'X51755',seq:'GGTCAGCCCAAGGCTGCCCCATCGGTCACTCTGTTCCCACCCTCCTCTGAGGAGCTTCAAGCCAACAAGGCCACACTGGTGTGTCTCGTAAGTGACTTCAACCCGGGAGCCGTGACAGTGGCCTGGAAGGCAGATGGCAGCCCCGTCAAGGTGGGAGTGGAGACCACCAAACCCTCCAAACAAAGCAACAACAAGTATGCGGCCAGCAGCTACCTGAGCCTGACGCCCGAGCAGTGGAAGTCCCACAGAAGCTACAGCTGCCGGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTGCAGAATGCTCT',functional:true}
};

// ── MC RUNNER ────────────────────────────────────────────────────
function mulberry32(a){ return function(){ a |= 0; a = a + 0x6D2B79F5 | 0;
  let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
  return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
let mcDownloadUrl = null;
const mcRunHistory = [];
function renderMCHistory(){
  const h=$('mcHistory'); if(!h) return;
  if(!mcRunHistory.length){ h.innerHTML=''; return; }
  h.innerHTML='<div class="hint" style="margin-top:14px;margin-bottom:6px"><b>Monte Carlo simulation history</b></div>'+
    mcRunHistory.map((r,idx)=>`<div class="mc-history-item" style="border-top:1px solid var(--border,#aaa);padding:8px 0">
      <div><b>Run ${idx+1}</b> — ${escHTML(r.lineageName)}, ${Number(r.n).toLocaleString()} cells, seed ${Number(r.seed)}</div>
      <div class="hint">Complete cells: <b>${r.complete}</b> (${(100*r.complete/r.n).toFixed(1)}%) · First chain: ${r.firstOK}/${r.n} · Second chain: ${r.secondOK}/${r.n}</div>
      <a class="buttonlike" href="${escAttr(r.url)}" download="${escAttr(r.filename)}">Download FASTA — ${Number(r.complete)} complete receptor pairs</a>
    </div>`).join('');
} 
function mcChain(locus, res, cellNo){
  if(!res || !res.ok) return null;
  return {id:`MC-${String(cellNo).padStart(6,'0')}-${locus}`, locus,
    role:chainRoleForLocus(locus), seq:res.fullSeq || res.seq || '',
    aa:res.fullAA || res.variableAA || '', V:res.V || '', J:res.J || '',
    C:res.constant && res.constant.gene || ''};
}
function chainRoleForLocus(locus){
  return locus==='IGH'?'heavy':locus==='IGK'?'kappa':locus==='IGL'?'lambda':
    locus==='TRB'?'beta':locus==='TRA'?'alpha':locus==='TRD'?'delta':'gamma';
}
function simulateCellDetailed(lin, rng, mode, cellNo){
  const L=LINEAGE[lin], tdt=true;
  const first=L.loci[0];
  let firstRes=null, firstChain=null;
  for(let a=0;a<2 && !(firstRes&&firstRes.ok);a++){
    const r=simulateLocus(first,rng,mode,tdt);
    if(r.ok){ firstRes=r; firstChain=mcChain(first,r,cellNo); }
  }
  const out={cellNo, firstLocus:first, firstAttempted:true, firstProductive:!!firstRes,
    secondLocus:null, secondProductive:false, complete:false, failure:null,
    chain1:firstChain, chain2:null};
  if(!firstRes){ out.failure='first-chain failure'; return out; }
  if(lin==='B'){
    /* Use the same stochastic light-chain strategy as the engine-level
       Monte Carlo model: initial κ/λ choice, κ editing/allelic switching,
       and λ/κ fallback probabilities.  The previous detailed-reporting path
       bypassed this function and therefore always tried κ first. */
    const light=simulateBLight(rng,mode);
    if(light && light.ok){
      out.secondLocus=light.locus;
      out.secondProductive=true;
      out.chain2=mcChain(light.locus,light.res,cellNo);
    }
  } else {
    const second=L.loci[1];
    out.secondLocus=second;
    for(let a=0;a<2 && !out.secondProductive;a++){
      const r=simulateLocus(second,rng,mode,tdt);
      if(r.ok){ out.secondProductive=true; out.chain2=mcChain(second,r,cellNo); }
    }
  }
  out.complete=!!(out.firstProductive && out.secondProductive && out.chain1 && out.chain2);
  if(!out.complete) out.failure='second-chain failure';
  return out;
}
function buildMCFasta(results, lin){
  const out=[];
  results.filter(x=>x.complete).forEach(x=>{
    const pairId=`MC-${String(x.cellNo).padStart(6,'0')}`;
    [x.chain1,x.chain2].forEach(c=>{
      out.push(`>${pairId}|lineage=${lin}|receptor_chain=${c.role}|locus=${c.locus}|V=${c.V||''}|J=${c.J||''}`);
      out.push(wrap60(c.seq));
    });
  });
  return out.join('\n') + (out.length?'\n':'');
}
$('mcBtn').onclick = () => {
  const requestedLin=$('mcLin').value, lin=LINEAGE[requestedLin] ? requestedLin : 'B';
  const n=Math.min(200000,Math.max(100,parseInt($('mcN').value,10)||1000));
  const seed = (window.crypto && crypto.getRandomValues) ? (() => { const a = new Uint32Array(1); crypto.getRandomValues(a); return a[0]; })() : ((Date.now() ^ Math.floor(performance.now()*1000)) >>> 0);
  const rng=mulberry32(seed), results=[];
  let firstOK=0, secondOK=0, complete=0, i=0;
  const btn=$('mcBtn'), progress=$('mcProgress'), bar=$('mcProgressBar'), ptxt=$('mcProgressText'), out=$('mcOut');
  btn.disabled=true; $('mcLin').disabled=true; $('mcN').disabled=true;
  progress.style.display='block'; out.innerHTML=''; bar.style.width='0%';
  ptxt.textContent=`Running 0 / ${n} cells (0.0%)`;
  const BATCH=10;
  const step=()=>{
    try{
      const end=Math.min(n,i+BATCH);
      for(;i<end;i++){
        const cellNo=i+1;
        const r=simulateCellDetailed(lin,rng,'hard',cellNo); results.push(r);
        if(r.firstProductive) firstOK++;
        if(r.secondProductive) secondOK++;
        if(r.complete) complete++;
      }
    }catch(err){
      progress.style.display='block';
      bar.style.width=(100*i/n).toFixed(2)+'%';
      ptxt.textContent=`Simulation stopped at ${i.toLocaleString()} / ${n.toLocaleString()} cells`;
      out.innerHTML=`<div class="hint"><b>Monte Carlo error:</b> ${escHTML(String(err && err.message ? err.message : err))}</div>`;
      btn.disabled=false; $('mcLin').disabled=false; $('mcN').disabled=false;
      console.error(err);
      return;
    }
    const pct=(100*i/n);
    bar.style.width=pct.toFixed(2)+'%';
    ptxt.textContent=`Running ${i.toLocaleString()} / ${n.toLocaleString()} cells (${pct.toFixed(1)}%)`;
    if(i<n){ requestAnimationFrame(step); return; }
    const firstFail=n-firstOK, secondFail=firstOK-secondOK;
    const fasta=buildMCFasta(results,lin);
    mcDownloadUrl=URL.createObjectURL(new Blob([fasta],{type:'text/plain'}));
    const pairCount=results.filter(x=>x.complete).length;
    const runRecord={
      lineage:lin,
      lineageName:LINEAGE[lin].name,
      n,
      seed,
      firstOK,
      secondOK,
      complete:pairCount,
      url:mcDownloadUrl,
      filename:`vdj_monte_carlo_run_${mcRunHistory.length+1}_${lin}_pairs.fasta`
    };
    mcRunHistory.push(runRecord);
    while(mcRunHistory.length>20){ const old=mcRunHistory.shift(); if(old && old.url) URL.revokeObjectURL(old.url); }
    bar.style.width='100%'; ptxt.textContent=`Completed ${n.toLocaleString()} / ${n.toLocaleString()} cells (100.0%)`;
    out.innerHTML = `<div class="hint" style="margin-bottom:8px"><b>Monte Carlo results</b> — ${LINEAGE[lin].name}, n = ${n.toLocaleString()} cells, random seed ${seed}.</div>`
      + `<table><tr><th>Outcome</th><th>Cells</th><th>Rate</th></tr>`
      + `<tr><td>${LINEAGE[lin].loci[0]} productive</td><td>${firstOK}</td><td>${(100*firstOK/n).toFixed(1)}%</td></tr>`
      + `<tr><td>${LINEAGE[lin].loci[0]} non-productive / both alleles failed</td><td>${firstFail}</td><td>${(100*firstFail/n).toFixed(1)}%</td></tr>`
      + `<tr><td>Second-chain productive</td><td>${secondOK}</td><td>${(100*secondOK/n).toFixed(1)}%</td></tr>`
      + `<tr><td>Second-chain failure after productive first chain</td><td>${secondFail}</td><td>${(100*secondFail/n).toFixed(1)}%</td></tr>`
      + `<tr><td><b>Complete cells / receptor pairs</b></td><td><b>${complete}</b></td><td><b>${(100*complete/n).toFixed(1)}%</b></td></tr></table>`
      + `<div class="hint" style="margin-top:8px">The FASTA contains both successfully recombined chains for every complete cell. The shared cell identifier links the two sequences into a receptor pair.</div>`
      + (pairCount ? `<a class="buttonlike" href="${mcDownloadUrl}" download="${runRecord.filename}">Download FASTA of ${pairCount} complete receptor pairs</a>` : `<div class="hint">No complete receptor pairs were produced, so there is no FASTA file to download.</div>`);
    renderMCHistory();
    btn.disabled=false; $('mcLin').disabled=false; $('mcN').disabled=false;
  };
  requestAnimationFrame(step);
};

/* ---------- boot ---------- */
loadGermline();
annotateLightLocusMetadata();
$('dataSrc').innerHTML = `Germline and reference sequences: <b>${escHTML(DATA_SRC)}</b>. Human immunoglobulin and T-cell receptor reference annotations are maintained separately from the rearrangement engine.`;
$('modeSel').onchange = e => { $('modeDesc').textContent = MODE_DESC[e.target.value]; };
$('modeDesc').textContent = MODE_DESC.basic;
$('startBtn').onclick = () => {
  const m = $('modeSel').value;
  $('setupPanel').style.display = 'none';
  if(m === 'basic'){ $('lineagePanel').style.display = 'none'; newCell(m, 'B'); }
  else $('lineagePanel').style.display = 'block';
  S = S || null;
  window._mode = m;
};
document.querySelectorAll('[data-lin]').forEach(b => {
  b.onclick = () => { $('lineagePanel').style.display = 'none'; newCell(window._mode || 'hard', b.dataset.lin); };
});
renderStats();

/* ---------- IGL J-C cassette model: GRCh38 reference haplotype ----------
   The GRCh38 reference IGL locus contains seven J-C cassettes. IMGT shows
   IGLC1/2/3/7 as functional in this reference haplotype; IGLC4/5/6 are
   non-functional. Each J is therefore permanently paired with its adjacent C.
   We keep that pairing as biological data rather than UI logic.

   Reference choice: GRCh38.p14. Current population studies demonstrate
   substantial IGL haplotype/C3 copy-number diversity and do not establish a
   single universally most-frequent complete haplotype, so GRCh38 is used as
   the canonical reference rather than claiming it is the modal haplotype.
*/
const IGL_JC_CASSETTES = [
  {j:'IGLJ1', c:'IGLC1', cAllele:'IGLC1*02', cAccession:'X51755', functional:true, genomicOrder:1, orientation:'direct'},
  {j:'IGLJ2', c:'IGLC2', cAllele:'IGLC2*01', cAccession:'J00253', functional:true, genomicOrder:2, orientation:'direct'},
  {j:'IGLJ3', c:'IGLC3', cAllele:'IGLC3*03', cAccession:'X06876', functional:true, genomicOrder:3, orientation:'direct'},
  {j:'IGLJ4', c:'IGLC4', cAllele:'IGLC4*01', cAccession:'J03009', functional:false, genomicOrder:4, orientation:'direct'},
  {j:'IGLJ5', c:'IGLC5', cAllele:'IGLC5*01', cAccession:'J03010', functional:false, genomicOrder:5, orientation:'direct'},
  {j:'IGLJ6', c:'IGLC6', cAllele:'IGLC6*01', cAccession:'J03011', functional:false, genomicOrder:6, orientation:'direct'},
  {j:'IGLJ7', c:'IGLC7', cAllele:'IGLC7*01', cAccession:'X51755', functional:true, genomicOrder:7, orientation:'direct'}
];
const IGL_JC_BY_J = Object.fromEntries(IGL_JC_CASSETTES.map(x=>[x.j,x]));
const IGL_JC_BY_C = Object.fromEntries(IGL_JC_CASSETTES.map(x=>[x.c,x]));

/* Reference-haplotype mature C-domain coding sequences. For the server-bound
   engine, keep these separate from genomic C-REGION records and splice metadata.
   These strings are the coding sequence that belongs in the exported mature
   receptor after J/C RNA splicing. */
const IGL_C_MODELS = {
  // These are mature coding sequences including the splice-derived first Gly codon.
  // For the genomic C-REGION model, the first 3 nt (GGT) are represented as the
  // J-derived G + genomic C-region GT at the splice junction.

  IGLC1:{id:'IGLC1*02',gene:'IGLC1',accession:'X51755',seq:'GGTCAGCCCAAGGCCAACCCCACTGTCACTCTGTTCCCGCCCTCCTCTGAGGAGCTCCAAGCCAACAAGGCCACACTAGTGTGTCTGATCAGTGACTTCTACCCGGGAGCTGTGACAGTGGCCTGGAAGGCAGATGGCAGCCCCGTCAAGGCGGGAGTGGAGACCACCAAACCCTCCAAACAGAGCAACAACAAGTACGCGGCCAGCAGCTACCTGAGCCTGACGCCCGAGCAGTGGAAGTCCCACAGAAGCTACAGCTGCCAGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTACAGAATGTTCATAG',functional:true},
  IGLC2:{id:'IGLC2*01',gene:'IGLC2',accession:'J00253',seq:'GGTCAGCCCAAGGCTGCCCCCTCGGTCACTCTGTTCCCGCCCTCCTCTGAGGAGCTTCAAGCCAACAAGGCCACACTGGTGTGTCTCATAAGTGACTTCTACCCGGGAGCCGTGACAGTGGCTTGGAAAGCAGATAGCAGCCCCGTCAAGGCGGGAGTGGAGACCACCACACCCTCCAAACAAAGCAACAACAAGTACGCGGCCAGCAGCTATCTGAGCCTGACGCCTGAGCAGTGGAAGTCCCACAGAAGCTACAGCTGCCAGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTACAGAATGTTCATAG',functional:true},
  IGLC3:{id:'IGLC3*03',gene:'IGLC3',accession:'X06876',seq:'GGTCAGCCCAAGGCTGCCCCCTCGGTCACTCTGTTCCCACCCTCCTCTGAGGAGCTTCAAGCCAACAAGGCCACACTGGTGTGTCTCATAAGTGACTTCTACCCGGGAGCCGTGACAGTGGCCTGGAAGGCAGATAGCAGCCCCGTCAAGGCGGGAGTGGAGACCACCACACCCTCCAAACAAAGCAACAACAAGTACGCGGCCAGCAGCTACCTGAGCCTGACGCCTGAGCAGTGGAAGTCCCACAAAAGCTACAGCTGCCAGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTACAGAATGTTCA',functional:true},
  IGLC4:{id:'IGLC4*01',gene:'IGLC4',accession:'J03009',seq:null,functional:false},
  IGLC5:{id:'IGLC5*01',gene:'IGLC5',accession:'J03010',seq:null,functional:false},
  IGLC6:{id:'IGLC6*01',gene:'IGLC6',accession:'J03011',seq:null,functional:false},
  IGLC7:{id:'IGLC7*01',gene:'IGLC7',accession:'X51755',seq:'GGTCAGCCCAAGGCTGCCCCATCGGTCACTCTGTTCCCACCCTCCTCTGAGGAGCTTCAAGCCAACAAGGCCACACTGGTGTGTCTCGTAAGTGACTTCAACCCGGGAGCCGTGACAGTGGCCTGGAAGGCAGATGGCAGCCCCGTCAAGGTGGGAGTGGAGACCACCAAACCCTCCAAACAAAGCAACAACAAGTATGCGGCCAGCAGCTACCTGAGCCTGACGCCCGAGCAGTGGAAGTCCCACAGAAGCTACAGCTGCCGGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTGCAGAATGCTCT',functional:true}
};

function iglCassetteForJ(jSeg){ return jSeg && IGL_JC_BY_J[jSeg.id] || null; }
function iglSelectedConstant(jSeg){ const c=iglConstantForJ(jSeg); return c ? {gene:c.gene,allele:c.id,accession:c.accession} : null; }
function iglConstantForJ(jSeg){
  const pair=iglCassetteForJ(jSeg); if(!pair) return null;
  return IGL_C_MODELS[pair.c] || null;
}
function annotateIGLLocusMetadata(){
  const by=new Map(IGL_JC_CASSETTES.map(x=>[x.j,x]));
  (DATA.IGLJ||[]).forEach(r=>{ const p=by.get(r.id); if(p){r.genomicOrder=p.genomicOrder;r.genomicOrientation=p.orientation;r.iglC=p.c;} });
  (DATA.IGLV||[]).forEach((r,i)=>{ if(r.genomicOrder==null) r.genomicOrder=i+1; if(r.genomicOrientation==null) r.genomicOrientation='direct'; });
}
annotateIGLLocusMetadata();

/* Lambda secondary-rearrangement state mirrors the existing kappa state model,
   but uses the actual ordered IGL J-C cassettes. Only downstream J-C cassettes
   remain available after a completed rearrangement. */
function initLambdaGenome(){
  const vs=(DATA.IGLV||[]).filter(r=>(r.func||'F')==='F').map(r=>({id:r.id,originalOrder:r.genomicOrder||0,originalOrientation:r.genomicOrientation||'direct',currentOrientation:r.genomicOrientation||'direct'})).sort((a,b)=>a.originalOrder-b.originalOrder);
  const js=IGL_JC_CASSETTES.map(x=>({id:x.j,genomicOrder:x.genomicOrder,orientation:x.orientation,cassette:x.c,functional:x.functional}));
  return {v:vs,j:js,usedJ:[],history:[]};
}
function lambdaStateForV(id){ return S&&S.lambdaGenome ? S.lambdaGenome.v.find(x=>x.id===id) : null; }
function lambdaAvailableVIds(){ return new Set((S&&S.lambdaGenome?S.lambdaGenome.v:[]).map(x=>x.id)); }
function lambdaAvailableJIds(){
  const g=S&&S.lambdaGenome; if(!g) return new Set();
  const used=g.j.filter(x=>g.usedJ.includes(x.id)).map(x=>x.genomicOrder);
  const last=used.length?Math.max(...used):-Infinity;
  return new Set(g.j.filter(x=>x.genomicOrder>last && x.functional).map(x=>x.id));
}
function applyLambdaRearrangement(V,J){
  if(!S||curLocus()!=='IGL'||!S.lambdaGenome||!V||!J) return null;
  const g=S.lambdaGenome, vi=g.v.findIndex(x=>x.id===V.id); if(vi<0) return null;
  const state=g.v[vi], before=g.v.slice(0,vi), downstream=g.v.slice(vi+1);
  let mechanism;
  if(state.currentOrientation==='direct'){
    g.v=before; mechanism='deletion';
  } else {
    g.v=before.concat(downstream.reverse().map(x=>Object.assign({},x,{currentOrientation:x.currentOrientation==='direct'?'opposite':x.currentOrientation==='opposite'?'direct':'unknown'})));
    mechanism='inversion';
  }
  g.usedJ.push(J.id);
  g.history.push({V:V.id,J:J.id,mechanism,originalOrder:state.originalOrder,originalOrientation:state.originalOrientation,currentOrientation:state.currentOrientation,remainingV:g.v.map(x=>x.id),remainingJ:g.j.filter(x=>!g.usedJ.includes(x.id)).map(x=>x.id)});
  return mechanism;
}
function lambdaEditAvailable(){ return editWouldLeaveChoices('IGL'); }
function lambdaGenomeSummary(){ return S&&S.lambdaGenome ? `${S.lambdaGenome.v.length} λ V segments and ${lambdaAvailableJIds().size} downstream functional J-C cassettes remain available on this allele.` : ''; }

/* Lambda constant selection is derived from the selected J-C cassette.
   IMGT displays the splice-derived first codon as part of the C-domain, but the
   genomic C-REGION starts with the two C nucleotides that pair with the terminal
   J donor G.  We therefore store the mature C-domain sequence separately and
   expose a genomic C model to the shared splice engine. */
function iglConstantForJ(jSeg){
  const pair=iglCassetteForJ(jSeg); if(!pair) return null;
  const mature=IGL_C_MODELS[pair.c];
  if(!mature || !mature.seq) return null;
  const genomicSeq=mature.seq.slice(3); // remove mature splice codon GGT
  return Object.assign({}, mature, {
    genomicSeq,
    jDonorBases:1,
    cSpliceBases:'GT',
    cSequenceTrim5:0,
    expectedJDonor:'G',
    matureSeq:mature.seq
  });
}
function iglSelectedConstant(jSeg){
  const c=iglConstantForJ(jSeg); return c ? {gene:c.gene,allele:c.id,accession:c.accession} : null;
}

/* Rebind the locus-specific constant model so the normal shared splice engine
   is used by both the interactive game and Monte Carlo. */
const _oldConstantModel = constantModel;
constantModel = function(locus,jSeg){
  if(locus==='IGL'){
    const c=iglConstantForJ(jSeg); if(!c || !c.genomicSeq) return null;
    return Object.assign({}, c, {seq:c.genomicSeq});
  }
  return _oldConstantModel(locus,jSeg);
};

/* ---------- λ constant-domain display during recombination ---------- */
function renderIGLConstantPreview(jSeg){
  if(curLocus()!=='IGL' || !jSeg) return '';
  const c=iglConstantForJ(jSeg);
  if(!c) return '';
  const mature=c.matureSeq || c.seq || '';
  const aa=translate(mature);
  return `<div class="endbox" style="margin-top:10px;border-left:3px solid var(--accent)">`+
    `<h3>Assigned λ constant domain — ${escHTML(c.id)}</h3>`+
    `<div class="hint">Automatically determined by the selected J–C cassette (${escHTML(jSeg.id)} → ${escHTML(c.gene)}). The user does not select the constant domain.</div>`+
    `<div class="hint mono" style="margin-top:6px"><b>Mature coding sequence</b></div>`+
    `<div class="strand seq wrappedSeq">5'-${escHTML(wrap60(mature))}-3'</div>`+
    `<div class="hint mono" style="margin-top:6px"><b>Translation</b></div>`+
    `<div class="strand seq wrappedSeq">${escHTML(wrap60(aa))}</div>`+
    `</div>`;
}

// ── IGL CONSTANT-REGION UI ───────────────────────────────────────
function iglCassetteForJ(jSeg){ return jSeg && IGL_JC_BY_J[jSeg.id] || null; }
function iglSelectedConstant(jSeg){ const c=iglConstantForJ(jSeg); return c ? {gene:c.gene,allele:c.id,accession:c.accession} : null; }
function iglConstantForJ(jSeg){
  const pair=iglCassetteForJ(jSeg); if(!pair) return null;
  return IGL_C_MODELS[pair.c] || null;
}
function annotateIGLLocusMetadata(){
  const by=new Map(IGL_JC_CASSETTES.map(x=>[x.j,x]));
  (DATA.IGLJ||[]).forEach(r=>{ const p=by.get(r.id); if(p){r.genomicOrder=p.genomicOrder;r.genomicOrientation=p.orientation;r.iglC=p.c;} });
  (DATA.IGLV||[]).forEach((r,i)=>{ if(r.genomicOrder==null) r.genomicOrder=i+1; if(r.genomicOrientation==null) r.genomicOrientation='direct'; });
}
annotateIGLLocusMetadata();

/* Lambda secondary-rearrangement state mirrors the existing kappa state model,
   but uses the actual ordered IGL J-C cassettes. Only downstream J-C cassettes
   remain available after a completed rearrangement. */
function initLambdaGenome(){
  const vs=(DATA.IGLV||[]).filter(r=>(r.func||'F')==='F').map(r=>({id:r.id,originalOrder:r.genomicOrder||0,originalOrientation:r.genomicOrientation||'direct',currentOrientation:r.genomicOrientation||'direct'})).sort((a,b)=>a.originalOrder-b.originalOrder);
  const js=IGL_JC_CASSETTES.map(x=>({id:x.j,genomicOrder:x.genomicOrder,orientation:x.orientation,cassette:x.c,functional:x.functional}));
  return {v:vs,j:js,usedJ:[],history:[]};
}
function lambdaStateForV(id){ return S&&S.lambdaGenome ? S.lambdaGenome.v.find(x=>x.id===id) : null; }
function lambdaAvailableVIds(){ return new Set((S&&S.lambdaGenome?S.lambdaGenome.v:[]).map(x=>x.id)); }
function lambdaAvailableJIds(){
  const g=S&&S.lambdaGenome; if(!g) return new Set();
  const used=g.j.filter(x=>g.usedJ.includes(x.id)).map(x=>x.genomicOrder);
  const last=used.length?Math.max(...used):-Infinity;
  return new Set(g.j.filter(x=>x.genomicOrder>last && x.functional).map(x=>x.id));
}
function applyLambdaRearrangement(V,J){
  if(!S||curLocus()!=='IGL'||!S.lambdaGenome||!V||!J) return null;
  const g=S.lambdaGenome, vi=g.v.findIndex(x=>x.id===V.id); if(vi<0) return null;
  const state=g.v[vi], before=g.v.slice(0,vi), downstream=g.v.slice(vi+1);
  let mechanism;
  if(state.currentOrientation==='direct'){
    g.v=before; mechanism='deletion';
  } else {
    g.v=before.concat(downstream.reverse().map(x=>Object.assign({},x,{currentOrientation:x.currentOrientation==='direct'?'opposite':x.currentOrientation==='opposite'?'direct':'unknown'})));
    mechanism='inversion';
  }
  g.usedJ.push(J.id);
  g.history.push({V:V.id,J:J.id,mechanism,originalOrder:state.originalOrder,originalOrientation:state.originalOrientation,currentOrientation:state.currentOrientation,remainingV:g.v.map(x=>x.id),remainingJ:g.j.filter(x=>!g.usedJ.includes(x.id)).map(x=>x.id)});
  return mechanism;
}
function lambdaEditAvailable(){ return editWouldLeaveChoices('IGL'); }
function lambdaGenomeSummary(){ return S&&S.lambdaGenome ? `${S.lambdaGenome.v.length} λ V segments and ${lambdaAvailableJIds().size} downstream functional J-C cassettes remain available on this allele.` : ''; }

/* Lambda constant selection is derived from the selected J-C cassette.
   IMGT displays the splice-derived first codon as part of the C-domain, but the
   genomic C-REGION starts with the two C nucleotides that pair with the terminal
   J donor G.  We therefore store the mature C-domain sequence separately and
   expose a genomic C model to the shared splice engine. */
function iglConstantForJ(jSeg){
  const pair=iglCassetteForJ(jSeg); if(!pair) return null;
  const mature=IGL_C_MODELS[pair.c];
  if(!mature || !mature.seq) return null;
  const genomicSeq=mature.seq.slice(3); // remove mature splice codon GGT
  return Object.assign({}, mature, {
    genomicSeq,
    jDonorBases:1,
    cSpliceBases:'GT',
    cSequenceTrim5:0,
    expectedJDonor:'G',
    matureSeq:mature.seq
  });
}
function iglSelectedConstant(jSeg){
  const c=iglConstantForJ(jSeg); return c ? {gene:c.gene,allele:c.id,accession:c.accession} : null;
}

/* Rebind the locus-specific constant model so the normal shared splice engine
   is used by both the interactive game and Monte Carlo. */
const _oldConstantModel = constantModel;
constantModel = function(locus,jSeg){
  if(locus==='IGL'){
    const c=iglConstantForJ(jSeg); if(!c || !c.genomicSeq) return null;
    return Object.assign({}, c, {seq:c.genomicSeq});
  }
  return _oldConstantModel(locus,jSeg);
};

/* ---------- λ constant-domain display during recombination ---------- */
function renderIGLConstantPreview(jSeg){
  if(curLocus()!=='IGL' || !jSeg) return '';
  const c=iglConstantForJ(jSeg);
  if(!c) return '';
  const mature=c.matureSeq || c.seq || '';
  const aa=translate(mature);
  return `<div class="endbox" style="margin-top:10px;border-left:3px solid var(--accent)">`+
    `<h3>Assigned λ constant domain — ${escHTML(c.id)}</h3>`+
    `<div class="hint">Automatically determined by the selected J–C cassette (${escHTML(jSeg.id)} → ${escHTML(c.gene)}). The user does not select the constant domain.</div>`+
    `<div class="hint mono" style="margin-top:6px"><b>Mature coding sequence</b></div>`+
    `<div class="strand seq wrappedSeq">5'-${escHTML(wrap60(mature))}-3'</div>`+
    `<div class="hint mono" style="margin-top:6px"><b>Translation</b></div>`+
    `<div class="strand seq wrappedSeq">${escHTML(wrap60(aa))}</div>`+
    `</div>`;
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

// Patch renderAll to also update the synapse workshop
const _renderAll_orig = renderAll;
function renderAll() { _renderAll_orig(); updateSynapseWorkshop(); }
