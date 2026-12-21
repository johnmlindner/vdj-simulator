// Monte Carlo panel: runs headless cells and presents summary/downloads.
import { escHTML, escAttr } from '../biology/core.js';
import { mulberry32, simulateBLight, simulateLocus } from '../biology/montecarlo.js';
import { LINEAGE } from '../data/segments.js';
import { wrap60 } from './render.js';

const $=id=>document.getElementById(id);
const runHistory=[];

function chainFromResult(locus,result,cellNumber){
  if(!result || !result.ok) return null;
  const role=locus==='IGH'?'heavy':locus==='IGK'?'kappa':locus==='IGL'?'lambda':
    locus==='TRB'?'beta':locus==='TRA'?'alpha':locus==='TRD'?'delta':'gamma';
  return {
    id:`MC-${String(cellNumber).padStart(6,'0')}-${locus}`,
    locus,
    role,
    seq:result.fullSeq || result.seq || '',
    aa:result.fullAA || result.variableAA || '',
    V:result.V || '',
    J:result.J || '',
    C:result.constant && result.constant.gene || ''
  };
}

function simulateCell(lin,rng,cellNumber){
  const lineage=LINEAGE[lin], first=lineage.loci[0];
  let firstResult=null, firstChain=null;
  for(let attempt=0;attempt<2 && !(firstResult&&firstResult.ok);attempt++){
    const result=simulateLocus(first,rng,'hard',true);
    if(result.ok){
      firstResult=result;
      firstChain=chainFromResult(first,result,cellNumber);
    }
  }

  const outcome={
    cellNumber,
    firstProductive:!!firstResult,
    secondProductive:false,
    complete:false,
    chain1:firstChain,
    chain2:null
  };
  if(!firstResult) return outcome;

  if(lin==='B'){
    const light=simulateBLight(rng,'hard');
    if(light && light.ok){
      outcome.secondProductive=true;
      outcome.chain2=chainFromResult(light.locus,light.res,cellNumber);
    }
  } else {
    const second=lineage.loci[1];
    for(let attempt=0;attempt<2 && !outcome.secondProductive;attempt++){
      const result=simulateLocus(second,rng,'hard',true);
      if(result.ok){
        outcome.secondProductive=true;
        outcome.chain2=chainFromResult(second,result,cellNumber);
      }
    }
  }

  outcome.complete=!!(outcome.firstProductive && outcome.secondProductive && outcome.chain1 && outcome.chain2);
  return outcome;
}

function buildFasta(results,lineage){
  const lines=[];
  results.filter(result=>result.complete).forEach(result=>{
    const pairId=`MC-${String(result.cellNumber).padStart(6,'0')}`;
    [result.chain1,result.chain2].forEach(chain=>{
      lines.push(`>${pairId}|lineage=${lineage}|receptor_chain=${chain.role}|locus=${chain.locus}|V=${chain.V}|J=${chain.J}`);
      lines.push(wrap60(chain.seq));
    });
  });
  return lines.join('\n')+(lines.length?'\n':'');
}

function renderHistory(){
  const history=$('mcHistory');
  if(!history) return;
  if(!runHistory.length){
    history.innerHTML='';
    return;
  }
  history.innerHTML='<div class="hint" style="margin-top:14px;margin-bottom:6px"><b>Monte Carlo simulation history</b></div>'+
    runHistory.map((run,index)=>`<div class="mc-history-item" style="border-top:1px solid var(--border,#aaa);padding:8px 0">
      <div><b>Run ${index+1}</b> — ${escHTML(run.lineageName)}, ${Number(run.cells).toLocaleString()} cells, seed ${Number(run.seed)}</div>
      <div class="hint">Complete cells: <b>${run.complete}</b> (${(100*run.complete/run.cells).toFixed(1)}%) · First chain: ${run.firstProductive}/${run.cells} · Second chain: ${run.secondProductive}/${run.cells}</div>
      <a class="buttonlike" href="${escAttr(run.url)}" download="${escAttr(run.filename)}">Download FASTA — ${Number(run.complete)} complete receptor pairs</a>
    </div>`).join('');
}

function runMonteCarlo(){
  const requestedLineage=$('mcLin').value;
  const lineage=LINEAGE[requestedLineage] ? requestedLineage : 'B';
  const cells=Math.min(200000,Math.max(100,parseInt($('mcN').value,10)||1000));
  const seed=(window.crypto && crypto.getRandomValues)
    ? (()=>{const values=new Uint32Array(1);crypto.getRandomValues(values);return values[0];})()
    : ((Date.now() ^ Math.floor(performance.now()*1000)) >>> 0);
  const rng=mulberry32(seed),results=[];
  let firstProductive=0,secondProductive=0,complete=0,index=0;
  const button=$('mcBtn'),progress=$('mcProgress'),bar=$('mcProgressBar');
  const progressText=$('mcProgressText'),output=$('mcOut');
  button.disabled=true;
  $('mcLin').disabled=true;
  $('mcN').disabled=true;
  progress.style.display='block';
  output.innerHTML='';
  bar.style.width='0%';
  progressText.textContent=`Running 0 / ${cells} cells (0.0%)`;

  const batchSize=10;
  const step=()=>{
    try{
      const end=Math.min(cells,index+batchSize);
      for(;index<end;index++){
        const result=simulateCell(lineage,rng,index+1);
        results.push(result);
        if(result.firstProductive) firstProductive++;
        if(result.secondProductive) secondProductive++;
        if(result.complete) complete++;
      }
    }catch(error){
      progress.style.display='block';
      bar.style.width=(100*index/cells).toFixed(2)+'%';
      progressText.textContent=`Simulation stopped at ${index.toLocaleString()} / ${cells.toLocaleString()} cells`;
      output.innerHTML=`<div class="hint"><b>Monte Carlo error:</b> ${escHTML(String(error && error.message ? error.message : error))}</div>`;
      button.disabled=false;
      $('mcLin').disabled=false;
      $('mcN').disabled=false;
      console.error(error);
      return;
    }

    const percent=100*index/cells;
    bar.style.width=percent.toFixed(2)+'%';
    progressText.textContent=`Running ${index.toLocaleString()} / ${cells.toLocaleString()} cells (${percent.toFixed(1)}%)`;
    if(index<cells){
      requestAnimationFrame(step);
      return;
    }

    const firstFailure=cells-firstProductive;
    const secondFailure=firstProductive-secondProductive;
    const fasta=buildFasta(results,lineage);
    const url=URL.createObjectURL(new Blob([fasta],{type:'text/plain'}));
    const pairCount=results.filter(result=>result.complete).length;
    const run={
      lineageName:LINEAGE[lineage].name,
      cells,
      seed,
      firstProductive,
      secondProductive,
      complete:pairCount,
      url,
      filename:`vdj_monte_carlo_run_${runHistory.length+1}_${lineage}_pairs.fasta`
    };
    runHistory.push(run);
    while(runHistory.length>20){
      const old=runHistory.shift();
      if(old && old.url) URL.revokeObjectURL(old.url);
    }
    bar.style.width='100%';
    progressText.textContent=`Completed ${cells.toLocaleString()} / ${cells.toLocaleString()} cells (100.0%)`;
    output.innerHTML=`<div class="hint" style="margin-bottom:8px"><b>Monte Carlo results</b> — ${LINEAGE[lineage].name}, n = ${cells.toLocaleString()} cells, random seed ${seed}.</div>`+
      `<table><tr><th>Outcome</th><th>Cells</th><th>Rate</th></tr>`+
      `<tr><td>${LINEAGE[lineage].loci[0]} productive</td><td>${firstProductive}</td><td>${(100*firstProductive/cells).toFixed(1)}%</td></tr>`+
      `<tr><td>${LINEAGE[lineage].loci[0]} non-productive / both alleles failed</td><td>${firstFailure}</td><td>${(100*firstFailure/cells).toFixed(1)}%</td></tr>`+
      `<tr><td>Second-chain productive</td><td>${secondProductive}</td><td>${(100*secondProductive/cells).toFixed(1)}%</td></tr>`+
      `<tr><td>Second-chain failure after productive first chain</td><td>${secondFailure}</td><td>${(100*secondFailure/cells).toFixed(1)}%</td></tr>`+
      `<tr><td><b>Complete cells / receptor pairs</b></td><td><b>${complete}</b></td><td><b>${(100*complete/cells).toFixed(1)}%</b></td></tr></table>`+
      `<div class="hint" style="margin-top:8px">The FASTA contains both successfully recombined chains for every complete cell. The shared cell identifier links the two sequences into a receptor pair.</div>`+
      (pairCount ? `<a class="buttonlike" href="${url}" download="${run.filename}">Download FASTA of ${pairCount} complete receptor pairs</a>` : `<div class="hint">No complete receptor pairs were produced, so there is no FASTA file to download.</div>`);
    renderHistory();
    button.disabled=false;
    $('mcLin').disabled=false;
    $('mcN').disabled=false;
  };
  requestAnimationFrame(step);
}

export function initMonteCarloPanel(){
  $('mcBtn').addEventListener('click',runMonteCarlo);
}
