// Filter selectable segments using the current cell's progress and locus state.
import { DATA } from '../biology/germline.js';
import { BASIC_SEGMENTS } from '../data/segments.js';
import {
  kappaAvailableJIds, kappaAvailableVIds,
  lambdaAvailableJIds, lambdaAvailableVIds
} from '../biology/light-genome.js';
import { trbJAllowedForD } from '../biology/segment-rules.js';

export function getSegmentPool(group,mode,session,locus){
  if(mode==='basic'){
    const ids=BASIC_SEGMENTS[group]||[];
    return ids.map(id=>(DATA[group]||[]).find(segment=>segment.id===id)).filter(Boolean);
  }

  let choices=(DATA[group]||[])
    .filter(segment=>(segment.func||'F')==='F');

  if(locus==='TRB' && session.step===0 && group==='TRBJ' && session.sel.left){
    choices=choices.filter(segment=>trbJAllowedForD(session.sel.left,segment));
  }

  if(locus==='IGK' && session.kappaGenome){
    if(group==='IGKV'){
      const available=kappaAvailableVIds(session.kappaGenome);
      const order=new Map(session.kappaGenome.v.map((segment,index)=>[segment.id,index]));
      choices=choices
        .filter(segment=>available.has(segment.id))
        .sort((a,b)=>(order.get(a.id)??9999)-(order.get(b.id)??9999));
    }
    if(group==='IGKJ'){
      const available=kappaAvailableJIds(session.kappaGenome);
      choices=choices
        .filter(segment=>available.has(segment.id))
        .sort((a,b)=>(a.genomicOrder??9999)-(b.genomicOrder??9999));
    }
  }

  if(locus==='IGL' && session.lambdaGenome){
    if(group==='IGLV'){
      const available=lambdaAvailableVIds(session.lambdaGenome);
      const order=new Map(session.lambdaGenome.v.map((segment,index)=>[segment.id,index]));
      choices=choices
        .filter(segment=>available.has(segment.id))
        .sort((a,b)=>(order.get(a.id)??9999)-(order.get(b.id)??9999));
    }
    if(group==='IGLJ'){
      const available=lambdaAvailableJIds(session.lambdaGenome);
      choices=choices
        .filter(segment=>available.has(segment.id))
        .sort((a,b)=>(a.genomicOrder??9999)-(b.genomicOrder??9999));
    }
  }

  return choices;
}
