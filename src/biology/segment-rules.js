// Compatibility rules that constrain which recombination segments may pair.
export function trbJAllowedForD(dSegment,jSegment){
  if(!dSegment || !jSegment) return true;
  if(dSegment.id==='TRBD1') return /^TRBJ1-/.test(jSegment.id) || /^TRBJ2-/.test(jSegment.id);
  if(dSegment.id==='TRBD2') return /^TRBJ2-/.test(jSegment.id);
  return true;
}
