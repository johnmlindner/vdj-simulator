// Monte Carlo simulation — DOM-free stochastic engine
import { comp, mkNT, toStr } from './core.js';
import { DATA } from './germline.js';
import {
  openHairpin, addN, tdtAllowed, ligateMC, assess, constantModel as _constantModel,
  basicPool, randDiscreteGaussian, randPoisson, randTdTBase, mcLambdaFor
} from './engine.js';
import { PLAN, LINEAGE, IGL_JC_CASSETTES } from '../data/segments.js';

export const MC_PARAMS = {
  hairpin: {
    distribution: 'discrete Gaussian',
    center: 0,
    sigma: 1,
    // No hard MC cutoff: the sequence length is the only physical bound.
    maxOffset: null
  },
  tdt: {
    nucleotideDistribution: { GC: 0.65, AT: 0.35 },
    poissonLambda: {
      // Mean total TdT N nucleotides per junction. The engine splits this
      // equally between the two coding ends (lambda/2 per eligible end).
      IGH: { DJ: 10, VDJ: 7 },
      IGK: { VJ: 0.8 },
      IGL: { VJ: 0.8 },
      TRB: { DJ: 6, VDJ: 5 },
      TRA: { VJ: 3.5 },
      TRD: { DJ: 8, VDJ: 8 },
      TRG: { VJ: 6 }
    }
  },
  lightChainSelection: {
    initial: { IGK: 0.55, IGL: 0.45 },
    afterKappaFailure: { edit: 0.50, otherAllele: 0.40, lambda: 0.10 },
    afterLambdaFailure: { otherAllele: 0.70, kappa: 0.30 },
    kappaMaxEditingAttemptsPerAllele: 4
  },
  segmentSelection: {
    weighting: 'equal'
  }
};

export function initKappaGenome(){
  const vs=(DATA.IGKV||[]).filter(r=>(r.func||'F')==='F' && r.genomicOrder!=null)
    .map(r=>({id:r.id,originalOrder:r.genomicOrder,originalOrientation:r.genomicOrientation||'unknown',currentOrientation:r.genomicOrientation||'unknown'}))
    .sort((a,b)=>a.originalOrder-b.originalOrder);
  const js=(DATA.IGKJ||[]).filter(r=>(r.func||'F')==='F' && r.genomicOrder!=null)
    .map(r=>({id:r.id,genomicOrder:r.genomicOrder,orientation:'direct'}))
    .sort((a,b)=>a.genomicOrder-b.genomicOrder);
  return {v:vs,j:js,usedJ:[],history:[]};
}
export function flipKappaOrientation(o){ return o==='direct'?'opposite':(o==='opposite'?'direct':'unknown'); }
export function kappaStateForV(id){ return S&&S.kappaGenome ? S.kappaGenome.v.find(x=>x.id===id) : null; }
export function kappaAvailableVIds(){ return new Set((S&&S.kappaGenome?S.kappaGenome.v:[]).map(x=>x.id)); }
export function kappaAvailableJIds(){
  const g=S&&S.kappaGenome;
  if(!g) return new Set();
  const usedOrders=g.j.filter(x=>g.usedJ.includes(x.id)).map(x=>x.genomicOrder);
  const last=usedOrders.length ? Math.max(...usedOrders) : -Infinity;
  return new Set(g.j.filter(x=>x.genomicOrder>last).map(x=>x.id));
}
export function applyKappaRearrangement(V,J){
  if(!S||curLocus()!=='IGK'||!S.kappaGenome||!V||!J) return null;
  const g=S.kappaGenome, vi=g.v.findIndex(x=>x.id===V.id); if(vi<0) return null;
  const state=g.v[vi], before=g.v.slice(0,vi), downstream=g.v.slice(vi+1);
  let mechanism;
  if(state.currentOrientation==='direct'){
    g.v=before; mechanism='deletion';
  } else {
    g.v=before.concat(downstream.reverse().map(x=>Object.assign({},x,{currentOrientation:flipKappaOrientation(x.currentOrientation)})));
    mechanism='inversion';
  }
  g.usedJ.push(J.id);
  g.history.push({V:V.id,J:J.id,mechanism,originalOrder:state.originalOrder,originalOrientation:state.originalOrientation,currentOrientation:state.currentOrientation,remainingV:g.v.map(x=>x.id),remainingJ:g.j.filter(x=>!g.usedJ.includes(x.id)).map(x=>x.id)});
  return mechanism;
}
export function kappaGenomeSummary(){
  if(!S||!S.kappaGenome) return '';
  return `${S.kappaGenome.v.length} κ V segments and ${kappaAvailableJIds().size} downstream J segments remain available on this allele.`;
}

export function trbJAllowedForD(dSeg, jSeg){
  if(!dSeg || !jSeg) return true;
  if(dSeg.id === 'TRBD1') return /^TRBJ1-/.test(jSeg.id) || /^TRBJ2-/.test(jSeg.id);
  if(dSeg.id === 'TRBD2') return /^TRBJ2-/.test(jSeg.id);
  return true;
}
export function pool(group, mode){
  if(mode === 'basic') return basicPool(group);
  const all = DATA[group] || [];
  let out = all.filter(r => (r.func || 'F') === 'F');
  if(S && curLocus && curLocus() === 'TRB' && S.step === 0 && group === 'TRBJ' && S.sel && S.sel.left){
    out = out.filter(r => trbJAllowedForD(S.sel.left, r));
  }
  if(S && curLocus && curLocus() === 'IGK' && S.kappaGenome){
    if(group === 'IGKV'){
      const ids=kappaAvailableVIds(); out=out.filter(r=>ids.has(r.id));
      const rank=new Map(S.kappaGenome.v.map((x,i)=>[x.id,i]));
      out.sort((a,b)=>(rank.get(a.id)??9999)-(rank.get(b.id)??9999));
    }
    if(group === 'IGKJ'){
      const ids=kappaAvailableJIds(); out=out.filter(r=>ids.has(r.id));
      out.sort((a,b)=>(a.genomicOrder??9999)-(b.genomicOrder??9999));
    }
  }
  if(S && curLocus && curLocus()==='IGL' && S.lambdaGenome){
    if(group === 'IGLV'){
      const ids=lambdaAvailableVIds(); out=out.filter(r=>ids.has(r.id));
      const rank=new Map(S.lambdaGenome.v.map((x,i)=>[x.id,i]));
      out.sort((a,b)=>(rank.get(a.id)??9999)-(rank.get(b.id)??9999));
    }
    if(group === 'IGLJ'){
      const ids=lambdaAvailableJIds(); out=out.filter(r=>ids.has(r.id));
      out.sort((a,b)=>(a.genomicOrder??9999)-(b.genomicOrder??9999));
    }
  }
  return out;
}

/* headless random play, for Monte Carlo */
export function randCut(rng, ntArr){
  // Monte Carlo is governed by the configured Gaussian distribution, not
  // the +/-4 nt teaching limit used by the guided UI. The coding-end length
  // is the only hard physical bound.
  const max=Math.max(0, ntArr.length-1);
  return randDiscreteGaussian(rng, -max, max, MC_PARAMS.hairpin.sigma, MC_PARAMS.hairpin.center);
}
export function randomJoin(leftNT, rightNT, rng, locus, stage){
  let L = openHairpin(leftNT, 'right', randCut(rng,leftNT));
  let R = openHairpin(rightNT, 'left', randCut(rng,rightNT));
  if(!L || !R) return null;
  // MC_PARAMS.lambda is the total mean N addition for this junction, not
  // the mean at each coding end. Split it equally between the two ends.
  // A given end receives N additions only when its exposed 3'-OH is TdT-eligible,
  // including a blunt end.
  const junctionLambda=mcLambdaFor(locus,stage);
  const endLambda=junctionLambda/2;
  if(endLambda>0){
    if(tdtAllowed(L)){
      let s=''; for(let i=0,n=randPoisson(rng,endLambda);i<n;i++) s+=randTdTBase(rng);
      if(s) L=addN(L,s);
    }
    if(tdtAllowed(R)){
      let s=''; for(let i=0,n=randPoisson(rng,endLambda);i<n;i++) s+=randTdTBase(rng);
      if(s) R=addN(R,s);
    }
  }
  return ligateMC(L,R);
}
export function simulateLocus(locus, rng, mode){
  const p = PLAN[locus];
  const pick = g => {
    const all = DATA[g] || [];
    const a = all.filter(r => (r.func || 'F') === 'F');
    return a.length ? a[Math.floor(rng() * a.length)] : null;
  };
  let J, D, mol, stage;
  if(p.D){
    D=pick(p.D); if(!D) return {ok:false};
    const jPool=(DATA[p.J]||[]).filter(r=>(r.func||'F')==='F' && trbJAllowedForD(D,r));
    if(!jPool.length) return {ok:false};
    J=jPool[Math.floor(rng()*jPool.length)];
    stage='DJ';
    const dj=randomJoin(mkNT(D.seq,'D'),mkNT(J.seq,'J'),rng,locus,stage);
    if(!dj) return {ok:false};
    const V=pick(p.V); if(!V) return {ok:false};
    stage='VDJ';
    mol=randomJoin(mkNT(V.seq,'V'),dj,rng,locus,stage);
  } else {
    const V=pick(p.V); J=pick(p.J);
    if(!V||!J) return {ok:false};
    stage='VJ';
    mol=randomJoin(mkNT(V.seq,'V'),mkNT(J.seq,'J'),rng,locus,stage);
  }
  if(!mol) return {ok:false};
  return assess(mol,J,locus);
}
export function weightedChoice(rng, choices){
  const available=choices.filter(x=>x.weight>0);
  const total=available.reduce((a,x)=>a+x.weight,0);
  if(!total) return null;
  let r=rng()*total;
  for(const x of available){ r-=x.weight; if(r<=0) return x.key; }
  return available[available.length-1].key;
}

/* Headless secondary-rearrangement engine for Monte Carlo. It mirrors the
   interactive κ/λ locus state: a failed rearrangement consumes the selected
   J-C cassette and updates the remaining V array according to direct vs
   inversional V-J joining. The caller decides whether to edit again, switch
   allele, or switch light-locus using the common MC probabilities. */
export function mcInitEditableGenome(locus){
  if(locus==='IGL') return initLambdaGenomeHeadless();
  const vs=(DATA.IGKV||[]).filter(r=>(r.func||'F')==='F' && r.genomicOrder!=null).map(r=>({id:r.id,seq:r.seq,originalOrder:r.genomicOrder,originalOrientation:r.genomicOrientation||'unknown',currentOrientation:r.genomicOrientation||'unknown'})).sort((a,b)=>a.originalOrder-b.originalOrder);
  const js=(DATA.IGKJ||[]).filter(r=>(r.func||'F')==='F' && r.genomicOrder!=null).map(r=>({id:r.id,seq:r.seq,genomicOrder:r.genomicOrder,orientation:'direct',functional:true})).sort((a,b)=>a.genomicOrder-b.genomicOrder);
  return {v:vs,j:js,usedJ:[],history:[]};
}
export function initLambdaGenomeHeadless(){
  const vs=(DATA.IGLV||[]).filter(r=>(r.func||'F')==='F').map((r,i)=>({id:r.id,seq:r.seq,originalOrder:r.genomicOrder||i+1,originalOrientation:r.genomicOrientation||'direct',currentOrientation:r.genomicOrientation||'direct'})).sort((a,b)=>a.originalOrder-b.originalOrder);
  return {v:vs,j:IGL_JC_CASSETTES.map(x=>{ const jr=(DATA.IGLJ||[]).find(r=>r.id===x.j); return {id:x.j,seq:jr&&jr.seq,genomicOrder:x.genomicOrder,orientation:x.orientation,functional:x.functional}; }),usedJ:[],history:[]};
}
export function mcAvailableJ(g){
  const used=g.j.filter(x=>g.usedJ.includes(x.id)).map(x=>x.genomicOrder);
  const last=used.length?Math.max(...used):-Infinity;
  return g.j.filter(x=>x.genomicOrder>last && x.functional);
}
export function mcApplyEditableRearrangement(g,V,J){
  const vi=g.v.findIndex(x=>x.id===V.id); if(vi<0) return null;
  const state=g.v[vi], before=g.v.slice(0,vi), downstream=g.v.slice(vi+1);
  let mechanism;
  if(state.currentOrientation==='direct'){ g.v=before; mechanism='deletion'; }
  else { g.v=before.concat(downstream.reverse().map(x=>Object.assign({},x,{currentOrientation:x.currentOrientation==='direct'?'opposite':'direct'}))); mechanism='inversion'; }
  g.usedJ.push(J.id); g.history.push({V:V.id,J:J.id,mechanism,remainingV:g.v.map(x=>x.id),remainingJ:mcAvailableJ(g).map(x=>x.id)});
  return mechanism;
}
export function simulateEditableLocus(locus,rng,mode,g){
  if(!g || !g.v.length || !mcAvailableJ(g).length) return {ok:false,exhausted:true};
  const Vs=g.v.slice(), Js=mcAvailableJ(g), V=Vs[Math.floor(rng()*Vs.length)], J=Js[Math.floor(rng()*Js.length)];
  const r=simulateLocusWithSegments(locus,V,J,rng,mode);
  if(r.ok) return {ok:true,res:r,V,J};
  mcApplyEditableRearrangement(g,V,J);
  return {ok:false,res:r,V,J,exhausted:!g.v.length||!mcAvailableJ(g).length};
}
export function simulateLocusWithSegments(locus,V,J,rng,mode){
  if(locus==='IGK'||locus==='IGL'){
    const mol=randomJoin(mkNT(V.seq,'V'),mkNT(J.seq,'J'),rng,locus,'VJ');
    if(!mol) return {ok:false};
    return assess(mol,J,locus);
  }
  return simulateLocus(locus,rng,mode);
}
export function simulateBLight(rng, mode){
  const k=[{available:true,editing:0,genome:mcInitEditableGenome('IGK')},{available:true,editing:0,genome:mcInitEditableGenome('IGK')}];
  const l=[{available:true,editing:0,genome:mcInitEditableGenome('IGL')},{available:true,editing:0,genome:mcInitEditableGenome('IGL')}];
  let current=weightedChoice(rng,[{key:'K0',weight:MC_PARAMS.lightChainSelection.initial.IGK},{key:'L0',weight:MC_PARAMS.lightChainSelection.initial.IGL}]);
  for(let guard=0;guard<40;guard++){
    if(!current) break;
    const type=current[0], idx=+current.slice(1);
    if(type==='K'){
      const st=k[idx]; if(!st.available){ current=null; continue; }
      const r=simulateEditableLocus('IGK',rng,mode,st.genome);
      if(r.ok) return {ok:true,locus:'IGK',res:r.res};
      st.editing++;
      /* A failed rearrangement that exhausts this allele must remove it from
         the choice pool immediately; otherwise fallback selection can keep
         returning an exhausted allele. */
      if(r.exhausted) st.available=false;
      const canEdit=st.available && st.editing<MC_PARAMS.lightChainSelection.kappaMaxEditingAttemptsPerAllele && st.genome.v.length && mcAvailableJ(st.genome).length;
      const other=idx===0?1:0, choices=[];
      if(canEdit) choices.push({key:'K'+idx,weight:MC_PARAMS.lightChainSelection.afterKappaFailure.edit});
      if(k[other].available) choices.push({key:'K'+other,weight:MC_PARAMS.lightChainSelection.afterKappaFailure.otherAllele});
      if(l.some(x=>x.available)) choices.push({key:'L'+(l[0].available?0:1),weight:MC_PARAMS.lightChainSelection.afterKappaFailure.lambda});
      current=weightedChoice(rng,choices);
      if(current && current!=='K'+idx) st.available=false;
    } else {
      const st=l[idx]; if(!st.available){ current=null; continue; }
      const r=simulateEditableLocus('IGL',rng,mode,st.genome);
      if(r.ok) return {ok:true,locus:'IGL',res:r.res};
      st.editing++;
      /* A failed rearrangement that exhausts this λ allele must remove it from
         the choice pool immediately, exactly as for κ. */
      if(r.exhausted) st.available=false;
      /* Lambda uses the same four-attempt editing capacity as κ. The requested
         probability table is reused: on a λ failure, editing again is treated
         as the within-locus option, while the remaining 70/30 weights govern
         leaving λ for the other λ allele or κ. */
      const canEdit=st.available && st.editing<MC_PARAMS.lightChainSelection.kappaMaxEditingAttemptsPerAllele && st.genome.v.length && mcAvailableJ(st.genome).length;
      const other=idx===0?1:0, choices=[];
      if(canEdit) choices.push({key:'L'+idx,weight:MC_PARAMS.lightChainSelection.afterKappaFailure.edit});
      if(l[other].available) choices.push({key:'L'+other,weight:MC_PARAMS.lightChainSelection.afterLambdaFailure.otherAllele});
      if(k.some(x=>x.available)) choices.push({key:'K'+k.findIndex(x=>x.available),weight:MC_PARAMS.lightChainSelection.afterLambdaFailure.kappa});
      current=weightedChoice(rng,choices);
      if(current && current!=='L'+idx) st.available=false;
    }
    if(!current){
      if(k.some(x=>x.available)) current='K'+k.findIndex(x=>x.available);
      else if(l.some(x=>x.available)) current='L'+l.findIndex(x=>x.available);
    }
  }
  return {ok:false};
}
export function simulateCell(lin, rng, mode){
  const L=LINEAGE[lin];
  const first=L.loci[0];
  let firstOK=false;
  for(let a=0;a<2&&!firstOK;a++) if(simulateLocus(first,rng,mode).ok) firstOK=true;
  if(!firstOK) return false;
  if(lin==='B') return simulateBLight(rng,mode).ok;
  const second=L.loci[1];
  for(let a=0;a<2;a++) if(simulateLocus(second,rng,mode).ok) return true;
  return false;
}

/* ============================================================
   GUI
   ============================================================ */
const $ = id => document.getElementById(id);
export let S = null;   // session state

/* Basic mode exposes one defined human Ig heavy-chain segment set. */
export const BASIC_SEGMENTS = {
  IGHV: ['IGHV1-69'],
  IGHD: ['IGHD4-4'],
  IGHJ: ['IGHJ3']
};
export const BASIC_VALIDATION = {
  'IGHV1-69': {allele:'IGHV1-69*01', accession:'L22582', status:'IMGT current F'},
  'IGHD4-4': {allele:'IGHD4-4*01', accession:'X13972', status:'IMGT current F'},
  'IGHJ3': {allele:'IGHJ3*02', accession:'X86355', status:'IMGT current F'}
};

export function iglCassetteForJ(jSeg){ return jSeg && IGL_JC_BY_J[jSeg.id] || null; }
export function iglSelectedConstant(jSeg){ const c=iglConstantForJ(jSeg); return c ? {gene:c.gene,allele:c.id,accession:c.accession} : null; }
export function iglConstantForJ(jSeg){
  const pair=iglCassetteForJ(jSeg); if(!pair) return null;
  return IGL_C_MODELS[pair.c] || null;
}
export function annotateIGLLocusMetadata(){
  const by=new Map(IGL_JC_CASSETTES.map(x=>[x.j,x]));
  (DATA.IGLJ||[]).forEach(r=>{ const p=by.get(r.id); if(p){r.genomicOrder=p.genomicOrder;r.genomicOrientation=p.orientation;r.iglC=p.c;} });
  (DATA.IGLV||[]).forEach((r,i)=>{ if(r.genomicOrder==null) r.genomicOrder=i+1; if(r.genomicOrientation==null) r.genomicOrientation='direct'; });
}
annotateIGLLocusMetadata();

/* Lambda secondary-rearrangement state mirrors the existing kappa state model,
   but uses the actual ordered IGL J-C cassettes. Only downstream J-C cassettes
   remain available after a completed rearrangement. */
export function initLambdaGenome(){
  const vs=(DATA.IGLV||[]).filter(r=>(r.func||'F')==='F').map(r=>({id:r.id,originalOrder:r.genomicOrder||0,originalOrientation:r.genomicOrientation||'direct',currentOrientation:r.genomicOrientation||'direct'})).sort((a,b)=>a.originalOrder-b.originalOrder);
  const js=IGL_JC_CASSETTES.map(x=>({id:x.j,genomicOrder:x.genomicOrder,orientation:x.orientation,cassette:x.c,functional:x.functional}));
  return {v:vs,j:js,usedJ:[],history:[]};
}
export function lambdaStateForV(id){ return S&&S.lambdaGenome ? S.lambdaGenome.v.find(x=>x.id===id) : null; }
export function lambdaAvailableVIds(){ return new Set((S&&S.lambdaGenome?S.lambdaGenome.v:[]).map(x=>x.id)); }
export function lambdaAvailableJIds(){
  const g=S&&S.lambdaGenome; if(!g) return new Set();
  const used=g.j.filter(x=>g.usedJ.includes(x.id)).map(x=>x.genomicOrder);
  const last=used.length?Math.max(...used):-Infinity;
  return new Set(g.j.filter(x=>x.genomicOrder>last && x.functional).map(x=>x.id));
}
export function applyLambdaRearrangement(V,J){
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
export function lambdaEditAvailable(){ return editWouldLeaveChoices('IGL'); }
export function lambdaGenomeSummary(){ return S&&S.lambdaGenome ? `${S.lambdaGenome.v.length} λ V segments and ${lambdaAvailableJIds().size} downstream functional J-C cassettes remain available on this allele.` : ''; }

/* Lambda constant selection is derived from the selected J-C cassette.
   IMGT displays the splice-derived first codon as part of the C-domain, but the
   genomic C-REGION starts with the two C nucleotides that pair with the terminal
   J donor G.  We therefore store the mature C-domain sequence separately and
   expose a genomic C model to the shared splice engine. */

function constantModel(locus,jSeg){
  if(locus==='IGL'){
    const c=iglConstantForJ(jSeg); if(!c || !c.genomicSeq) return null;
    return Object.assign({}, c, {seq:c.genomicSeq});
  }
  return _constantModel(locus,jSeg);
}

/* ---------- λ constant-domain display during recombination ---------- */
export function renderIGLConstantPreview(jSeg){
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

/* Seeded PRNG (Mulberry32) for reproducible Monte Carlo runs */
export function mulberry32(seed){
  return function(){
    seed |= 0; seed = seed + 0x6D2B79F5 | 0;
    let t = Math.imul(seed ^ seed >>> 15, 1 | seed);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
    return ((t ^ t >>> 14) >>> 0) / 4294967296;
  };
}

/* Per-genome J availability helpers (passed a genome object directly, not global S) */
export function kappaAvailableJIdsForGenome(g){
  if(!g) return new Set();
  const used = g.j.filter(x => g.usedJ.includes(x.id)).map(x => x.genomicOrder);
  const last = used.length ? Math.max(...used) : -Infinity;
  return new Set(g.j.filter(x => x.genomicOrder > last && x.functional !== false).map(x => x.id));
}

export function lambdaAvailableJIdsForGenome(g){
  if(!g) return new Set();
  const used = g.j.filter(x => g.usedJ.includes(x.id)).map(x => x.genomicOrder);
  const last = used.length ? Math.max(...used) : -Infinity;
  return new Set(g.j.filter(x => x.genomicOrder > last && x.functional !== false).map(x => x.id));
}
