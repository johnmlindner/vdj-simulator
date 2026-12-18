// Germline data management
import { EMBEDDED_GERMLINE } from '../data/germline.js';
import { FALLBACK, IGK_META_ORDER, IGK_META_ORIENT, IGKJ_META_ORDER, IGL_JC_CASSETTES } from '../data/segments.js';

export let DATA = {};
export let DATA_SRC = 'built-in fallback';
export let D_NOTE   = '';

/* ---------- germline loading, with D sanity-filter ---------- */
const HEPT_3 = ['CACAGTG','CACTGTG'];     // heptamer 3' of a D segment
const HEPT_5 = ['CACTGTG','CACAGTG'];     // heptamer 5' of a D (revcomp form)

function trimDGeneUnit(s){
  /* Harvested "D-GENE-UNIT" records carry segment + both RSSs.
     Recover the D-REGION by locating the flanking heptamers. */
  if(s.length <= 40) return s;
  let start = 0, end = s.length;
  for(const h of HEPT_5){
    const i = s.indexOf(h);
    if(i >= 0 && i < s.length/2){ start = Math.max(start, i + h.length); break; }
  }
  for(const h of HEPT_3){
    const i = s.lastIndexOf(h);
    if(i > s.length/2){ end = Math.min(end, i); break; }
  }
  const core = s.slice(start, end);
  return (core.length >= 6 && core.length <= 40) ? core : s;
}

let DATA = {}, DATA_SRC = 'built-in fallback', D_NOTE = '';
function loadGermline(){
  const ext = EMBEDDED_GERMLINE;
  const groups = Object.keys(FALLBACK);
  const notes = [];
  groups.forEach(g => {
    let recs = (ext && Array.isArray(ext[g])) ? ext[g].slice() : null;
    if(recs && recs.length){
      recs = recs.map(r => {
        const o = Object.assign({}, r);
        o.seq = (o.seq || '').toUpperCase().replace(/[^ACGT]/g,'');
        if(g.endsWith('D')){
          /* Some harvested D-GENE-UNIT records contain flanking material rather
             than a bare D-REGION.  TRDD1/2 do not contain the canonical heptamer
             strings expected by the old heuristic, so that heuristic discarded
             them.  Use the validated coding sequence already carried by the
             simulator fallback when the trim fails. */
          const fb = (FALLBACK[g] || []).find(x => x.id === o.id);
          const trimmed = trimDGeneUnit(o.seq);
          if(fb && (trimmed.length < 6 || trimmed.length > 40)) o.seq = fb.seq;
          else o.seq = trimmed;
        }
        return o;
      }).filter(r => {
        if(!r.seq) return false;
        if(g.endsWith('D')) return r.seq.length >= 6 && r.seq.length <= 40;
        return r.seq.length >= 8;
      });
    }
    if(recs && recs.length){ DATA[g] = recs; }
    else {
      DATA[g] = FALLBACK[g];
      if(ext) notes.push(g);
    }
  });
  if(ext) DATA_SRC = 'embedded reference data (IMGT/GENE-DB harvest; IGHD/IGHJ cross-checked against OGRDB)';
  if(notes.length) D_NOTE = 'fell back to built-in for: ' + notes.join(', ');
  /* default frameOffset for any J lacking one */
  groups.filter(g => g.endsWith('J')).forEach(g => {
    DATA[g].forEach(r => { if(typeof r.frameOffset !== 'number') r.frameOffset = 0; });
  });
}

export function loadGermlineData() {
  loadGermline();
  annotateLightLocusMetadata();
}

function annotateLightLocusMetadata() {
  (DATA.IGKV||[]).forEach(r=>{
    if(IGK_META_ORDER[r.id]!=null){r.genomicOrder=IGK_META_ORDER[r.id];r.genomicOrientation=IGK_META_ORIENT[r.id]||'unknown';}
  });
  (DATA.IGKJ||[]).forEach(r=>{
    if(IGKJ_META_ORDER[r.id]!=null){r.genomicOrder=IGKJ_META_ORDER[r.id];r.genomicOrientation='direct';}
  });
  (DATA.IGLJ||[]).forEach(r=>{
    const cas=IGL_JC_CASSETTES.find(x=>x.j===r.id);
    if(cas){r.genomicOrder=cas.genomicOrder;r.genomicOrientation=cas.orientation;r.functional=cas.functional;}
  });
}
