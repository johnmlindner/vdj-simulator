// Per-cell V/J availability for the kappa and lambda light-chain loci.
import { DATA } from './germline.js';
import { IGL_JC_CASSETTES } from '../data/segments.js';

export function initKappaGenome(){
  const v=(DATA.IGKV||[])
    .filter(segment=>(segment.func||'F')==='F' && segment.genomicOrder!=null)
    .map(segment=>({
      id:segment.id,
      seq:segment.seq,
      originalOrder:segment.genomicOrder,
      originalOrientation:segment.genomicOrientation||'unknown',
      currentOrientation:segment.genomicOrientation||'unknown'
    }))
    .sort((a,b)=>a.originalOrder-b.originalOrder);
  const j=(DATA.IGKJ||[])
    .filter(segment=>(segment.func||'F')==='F' && segment.genomicOrder!=null)
    .map(segment=>({id:segment.id,seq:segment.seq,genomicOrder:segment.genomicOrder,orientation:'direct'}))
    .sort((a,b)=>a.genomicOrder-b.genomicOrder);
  return {v,j,usedJ:[],history:[]};
}

export function initLambdaGenome(){
  const v=(DATA.IGLV||[])
    .filter(segment=>(segment.func||'F')==='F')
    .map((segment,index)=>({
      id:segment.id,
      seq:segment.seq,
      originalOrder:segment.genomicOrder||index+1,
      originalOrientation:segment.genomicOrientation||'direct',
      currentOrientation:segment.genomicOrientation||'direct'
    }))
    .sort((a,b)=>a.originalOrder-b.originalOrder);
  const j=IGL_JC_CASSETTES.map(cassette=>({
    id:cassette.j,
    seq:(DATA.IGLJ||[]).find(segment=>segment.id===cassette.j)?.seq,
    genomicOrder:cassette.genomicOrder,
    orientation:cassette.orientation,
    cassette:cassette.c,
    functional:cassette.functional
  }));
  return {v,j,usedJ:[],history:[]};
}

export function kappaStateForV(genome,id){
  return genome ? genome.v.find(segment=>segment.id===id) : null;
}

export function lambdaStateForV(genome,id){
  return genome ? genome.v.find(segment=>segment.id===id) : null;
}

export function kappaAvailableVIds(genome){
  return new Set((genome?.v||[]).map(segment=>segment.id));
}

export function lambdaAvailableVIds(genome){
  return new Set((genome?.v||[]).map(segment=>segment.id));
}

export function kappaAvailableJIds(genome){
  return availableJIds(genome);
}

export function lambdaAvailableJIds(genome){
  return availableJIds(genome);
}

function availableJIds(genome){
  if(!genome) return new Set();
  const usedOrders=genome.j
    .filter(segment=>genome.usedJ.includes(segment.id))
    .map(segment=>segment.genomicOrder);
  const lastUsed=usedOrders.length ? Math.max(...usedOrders) : -Infinity;
  return new Set(genome.j
    .filter(segment=>segment.genomicOrder>lastUsed && segment.functional!==false)
    .map(segment=>segment.id));
}

export function kappaAvailableJIdsForGenome(genome){
  return kappaAvailableJIds(genome);
}

export function lambdaAvailableJIdsForGenome(genome){
  return lambdaAvailableJIds(genome);
}

export function applyKappaRearrangement(genome,V,J){
  return applyRearrangement(genome,V,J);
}

export function applyLambdaRearrangement(genome,V,J){
  return applyRearrangement(genome,V,J);
}

function applyRearrangement(genome,V,J){
  if(!genome || !V || !J) return null;
  const index=genome.v.findIndex(segment=>segment.id===V.id);
  if(index<0) return null;

  const state=genome.v[index];
  const upstream=genome.v.slice(0,index);
  const downstream=genome.v.slice(index+1);
  const mechanism=state.currentOrientation==='direct' ? 'deletion' : 'inversion';
  genome.v=mechanism==='deletion'
    ? upstream
    : upstream.concat(downstream.reverse().map(segment=>({
      ...segment,
      currentOrientation:flipOrientation(segment.currentOrientation)
    })));
  genome.usedJ.push(J.id);
  genome.history.push({
    V:V.id,
    J:J.id,
    mechanism,
    originalOrder:state.originalOrder,
    originalOrientation:state.originalOrientation,
    currentOrientation:state.currentOrientation,
    remainingV:genome.v.map(segment=>segment.id),
    remainingJ:genome.j
      .filter(segment=>!genome.usedJ.includes(segment.id))
      .map(segment=>segment.id)
  });
  return mechanism;
}

export function kappaGenomeSummary(genome){
  if(!genome) return '';
  return `${genome.v.length} κ V segments and ${kappaAvailableJIds(genome).size} downstream J segments remain available on this allele.`;
}

export function lambdaGenomeSummary(genome){
  if(!genome) return '';
  return `${genome.v.length} λ V segments and ${lambdaAvailableJIds(genome).size} downstream functional J-C cassettes remain available on this allele.`;
}

function flipOrientation(orientation){
  if(orientation==='direct') return 'opposite';
  if(orientation==='opposite') return 'direct';
  return 'unknown';
}
