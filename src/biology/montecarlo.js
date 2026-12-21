// Monte Carlo simulation — DOM-free stochastic engine
import { mkNT } from './core.js';
import { DATA } from './germline.js';
import {
  openHairpin, addN, tdtAllowed, ligateMC, assess
} from './engine.js';
import { PLAN, LINEAGE } from '../data/segments.js';
import { initKappaGenome, initLambdaGenome, kappaAvailableJIds } from './light-genome.js';
import { trbJAllowedForD } from './segment-rules.js';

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

function randDiscreteGaussian(rng,min,max,sigma=1,center=0){
  const values=[];
  let total=0;
  for(let value=min;value<=max;value++){
    const distance=(value-center)/sigma;
    const weight=Math.exp(-0.5*distance*distance);
    values.push([value,weight]);
    total+=weight;
  }
  let choice=rng()*total;
  for(const [value,weight] of values){
    choice-=weight;
    if(choice<=0) return value;
  }
  return values[values.length-1][0];
}

function randPoisson(rng,lambda){
  if(lambda<=0) return 0;
  const threshold=Math.exp(-lambda);
  let count=0,probability=1;
  do{
    count++;
    probability*=rng();
  }while(probability>threshold);
  return count-1;
}

function randTdTBase(rng){
  if(rng()<MC_PARAMS.tdt.nucleotideDistribution.GC) return rng()<0.5?'G':'C';
  return rng()<0.5?'A':'T';
}

function mcLambdaFor(locus,stage){
  const parameters=MC_PARAMS.tdt.poissonLambda[locus];
  return parameters && parameters[stage]!=null ? parameters[stage] : 0;
}

/* headless random play, for Monte Carlo */
export function mulberry32(seed){
  return function(){
    seed |= 0; seed = seed + 0x6D2B79F5 | 0;
    let t = Math.imul(seed ^ seed >>> 15, 1 | seed);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
    return ((t ^ t >>> 14) >>> 0) / 4294967296;
  };
}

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
  return locus==='IGL' ? initLambdaGenome() : initKappaGenome();
}
export function mcAvailableJ(g){
  const available=kappaAvailableJIds(g);
  return g.j.filter(segment=>available.has(segment.id));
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
