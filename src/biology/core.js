// Pure utilities — no DOM dependencies
export const COMP = {A:'T',C:'G',G:'C',T:'A',N:'N'};
export const comp = b => COMP[b] || 'N';
export const revcompNT = arr => arr.slice().reverse().map(n => ({b:comp(n.b), src:'P'}));
export const toStr = arr => arr.map(n => n.b).join('');
export const mkNT  = (s, src) => s.toUpperCase().split('').map(b => ({b, src}));

export const CODONS = {
  TTT:'F',TTC:'F',TTA:'L',TTG:'L',CTT:'L',CTC:'L',CTA:'L',CTG:'L',
  ATT:'I',ATC:'I',ATA:'I',ATG:'M',GTT:'V',GTC:'V',GTA:'V',GTG:'V',
  TCT:'S',TCC:'S',TCA:'S',TCG:'S',CCT:'P',CCC:'P',CCA:'P',CCG:'P',
  ACT:'T',ACC:'T',ACA:'T',ACG:'T',GCT:'A',GCC:'A',GCA:'A',GCG:'A',
  TAT:'Y',TAC:'Y',TAA:'*',TAG:'*',CAT:'H',CAC:'H',CAA:'Q',CAG:'Q',
  AAT:'N',AAC:'N',AAA:'K',AAG:'K',GAT:'D',GAC:'D',GAA:'E',GAG:'E',
  TGT:'C',TGC:'C',TGA:'*',TGG:'W',CGT:'R',CGC:'R',CGA:'R',CGG:'R',
  AGT:'S',AGC:'S',AGA:'R',AGG:'R',GGT:'G',GGC:'G',GGA:'G',GGG:'G'
};
export function translate(s) {
  let aa=''; for (let i=0; i+3<=s.length; i+=3) aa+=(CODONS[s.slice(i,i+3)]||'X'); return aa;
}
export function escHTML(v) {
  return String(v==null?'':v).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;').replace(/'/g,'&#39;');
}
export const escAttr = escHTML;
const _m=new Map();
export function storageGet(k){try{const v=window.localStorage.getItem(k);if(v!==null)return v;}catch(e){}return _m.has(k)?_m.get(k):null;}
export function storageSet(k,v){const s=String(v);_m.set(k,s);try{window.localStorage.setItem(k,s);}catch(e){}}
export function storageRemove(k){_m.delete(k);try{window.localStorage.removeItem(k);}catch(e){}}
export function parseStoredArray(k){try{const v=JSON.parse(storageGet(k)||'[]');return Array.isArray(v)?v:[];}catch(e){return[];}}
export function parseStoredObject(k){try{const v=JSON.parse(storageGet(k)||'{}');return(v&&typeof v==='object'&&!Array.isArray(v))?v:{};}catch(e){return{};}}
