// Local counters and saved receptor sequences.
import {
  escHTML, storageSet, storageRemove, parseStoredArray, parseStoredObject
} from '../biology/core.js';
import { LINEAGE } from '../data/segments.js';

const STATS_KEY='vdj_stats_v24';
const CHAINS_KEY='vdj_success_v24';
const RECEPTORS_KEY='vdj_receptors_v24';

export function getSavedChains(){
  return parseStoredArray(CHAINS_KEY)
    .filter(chain=>chain && typeof chain==='object' && typeof chain.id==='string' && typeof chain.seq==='string');
}

function getSavedReceptors(){
  return parseStoredArray(RECEPTORS_KEY)
    .filter(receptor=>receptor && typeof receptor==='object' && typeof receptor.id==='string');
}

function getStats(){
  return parseStoredObject(STATS_KEY);
}

export function bumpStats(lineage,locus,productive){
  const stats=getStats();
  stats[lineage]=stats[lineage]||{cells:0,chains:{}};
  stats[lineage].chains[locus]=stats[lineage].chains[locus]||{n:0,ok:0};
  stats[lineage].chains[locus].n++;
  if(productive) stats[lineage].chains[locus].ok++;
  storageSet(STATS_KEY,JSON.stringify(stats));
  renderStats();
}

export function bumpCellStarted(lineage){
  const stats=getStats();
  stats[lineage]=stats[lineage]||{started:0,cells:0,chains:{}};
  stats[lineage].started=(stats[lineage].started||0)+1;
  storageSet(STATS_KEY,JSON.stringify(stats));
}

export function bumpCellSuccess(lineage){
  const stats=getStats();
  stats[lineage]=stats[lineage]||{cells:0,chains:{}};
  stats[lineage].cells=(stats[lineage].cells||0)+1;
  storageSet(STATS_KEY,JSON.stringify(stats));
  renderStats();
}

export function saveSuccess(chain){
  try{
    const saved=getSavedChains();
    saved.push(chain);
    storageSet(CHAINS_KEY,JSON.stringify(saved.slice(-1000)));
  }catch(error){
    console.error('Unable to save the productive chain locally.',error);
  }
}

export function saveReceptor(lineage,heavy,light,cellId){
  try{
    const saved=getSavedReceptors();
    if(saved.some(receptor=>receptor.cellId===cellId)) return;
    saved.push({id:cellId,lineage,heavyId:heavy.id,lightId:light.id,heavy:heavy.id,light:light.id,t:Date.now()});
    storageSet(RECEPTORS_KEY,JSON.stringify(saved.slice(-500)));
  }catch(error){
    console.error('Unable to save the receptor locally.',error);
  }
}

export function renderStats(){
  const stats=getStats();
  const nonNegativeInteger=value=>{
    const number=Number(value);
    return Number.isFinite(number) && number>=0 ? Math.floor(number) : 0;
  };
  let html='<table><tr><th>Lineage / chain</th><th>Joins</th><th>Functional</th><th>Rate</th></tr>';
  Object.keys(LINEAGE).forEach(lineage=>{
    const row=stats[lineage] && typeof stats[lineage]==='object' ? stats[lineage] : {cells:0,started:0,chains:{}};
    const started=nonNegativeInteger(row.started), complete=nonNegativeInteger(row.cells);
    html+=`<tr><td><b>${escHTML(LINEAGE[lineage].name)}</b></td><td colspan=2>complete cells: <b>${complete}</b> / cells started: <b>${started}</b></td><td>${started?(100*complete/started).toFixed(1)+'%':'&mdash;'}</td></tr>`;
    LINEAGE[lineage].loci.forEach(locus=>{
      const count=row.chains && typeof row.chains==='object' && row.chains[locus] && typeof row.chains[locus]==='object' ? row.chains[locus] : {n:0,ok:0};
      const joins=nonNegativeInteger(count.n), productive=Math.min(joins,nonNegativeInteger(count.ok));
      html+=`<tr><td>&nbsp;&nbsp;${escHTML(LINEAGE[lineage].label[locus]||locus)}</td><td>${joins}</td><td>${productive}</td><td>${joins?(100*productive/joins).toFixed(1)+'%':'&mdash;'}</td></tr>`;
    });
  });
  const totals=Object.keys(LINEAGE).reduce((sum,lineage)=>{
    const row=stats[lineage] && typeof stats[lineage]==='object' ? stats[lineage] : {};
    return {started:sum.started+nonNegativeInteger(row.started),complete:sum.complete+nonNegativeInteger(row.cells)};
  },{started:0,complete:0});
  html+=`<tr><td><b>All lineages</b></td><td colspan=2>complete cells: <b>${totals.complete}</b> / cells started: <b>${totals.started}</b></td><td>${totals.started?(100*totals.complete/totals.started).toFixed(1)+'%':'&mdash;'}</td></tr>`;
  const chains=getSavedChains(),receptors=getSavedReceptors();
  html+='</table><div class="hint" style="margin-top:8px">Saved productive chains: <b>'+chains.length+'</b> &nbsp; Complete receptors: <b>'+receptors.length+'</b></div>';
  if(chains.length){
    html+='<div class="fasta" style="margin-top:8px"><b>Saved productive chains</b>';
    chains.slice(-12).reverse().forEach(chain=>{
      html+=`<div class="hint mono">${escHTML(chain.id)} &mdash; ${escHTML(chain.locus)}</div>`;
    });
    html+='</div>';
  }
  document.getElementById('statsBody').innerHTML=html;
}

export function resetStats(){
  storageRemove(STATS_KEY);
  storageRemove(CHAINS_KEY);
  storageRemove(RECEPTORS_KEY);
  renderStats();
}
