// GRCh38.p14 lambda J-C pairing and mature constant-region reference sequences.
import { DATA } from './germline.js';
import { IGL_JC_CASSETTES } from '../data/segments.js';

const cassetteByJ=new Map(IGL_JC_CASSETTES.map(cassette=>[cassette.j,cassette]));

const constantModels={
  IGLC1:{id:'IGLC1*02',gene:'IGLC1',accession:'X51755',seq:'GGTCAGCCCAAGGCCAACCCCACTGTCACTCTGTTCCCGCCCTCCTCTGAGGAGCTCCAAGCCAACAAGGCCACACTAGTGTGTCTGATCAGTGACTTCTACCCGGGAGCTGTGACAGTGGCCTGGAAGGCAGATGGCAGCCCCGTCAAGGCGGGAGTGGAGACCACCAAACCCTCCAAACAGAGCAACAACAAGTACGCGGCCAGCAGCTACCTGAGCCTGACGCCCGAGCAGTGGAAGTCCCACAGAAGCTACAGCTGCCAGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTACAGAATGTTCATAG',functional:true},
  IGLC2:{id:'IGLC2*01',gene:'IGLC2',accession:'J00253',seq:'GGTCAGCCCAAGGCTGCCCCCTCGGTCACTCTGTTCCCGCCCTCCTCTGAGGAGCTTCAAGCCAACAAGGCCACACTGGTGTGTCTCATAAGTGACTTCTACCCGGGAGCCGTGACAGTGGCTTGGAAAGCAGATAGCAGCCCCGTCAAGGCGGGAGTGGAGACCACCACACCCTCCAAACAAAGCAACAACAAGTACGCGGCCAGCAGCTATCTGAGCCTGACGCCTGAGCAGTGGAAGTCCCACAGAAGCTACAGCTGCCAGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTACAGAATGTTCATAG',functional:true},
  IGLC3:{id:'IGLC3*03',gene:'IGLC3',accession:'X06876',seq:'GGTCAGCCCAAGGCTGCCCCCTCGGTCACTCTGTTCCCACCCTCCTCTGAGGAGCTTCAAGCCAACAAGGCCACACTGGTGTGTCTCATAAGTGACTTCTACCCGGGAGCCGTGACAGTGGCCTGGAAGGCAGATAGCAGCCCCGTCAAGGCGGGAGTGGAGACCACCACACCCTCCAAACAAAGCAACAACAAGTACGCGGCCAGCAGCTACCTGAGCCTGACGCCTGAGCAGTGGAAGTCCCACAAAAGCTACAGCTGCCAGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTACAGAATGTTCA',functional:true},
  IGLC4:{id:'IGLC4*01',gene:'IGLC4',accession:'J03009',seq:null,functional:false},
  IGLC5:{id:'IGLC5*01',gene:'IGLC5',accession:'J03010',seq:null,functional:false},
  IGLC6:{id:'IGLC6*01',gene:'IGLC6',accession:'J03011',seq:null,functional:false},
  IGLC7:{id:'IGLC7*01',gene:'IGLC7',accession:'X51755',seq:'GGTCAGCCCAAGGCTGCCCCATCGGTCACTCTGTTCCCACCCTCCTCTGAGGAGCTTCAAGCCAACAAGGCCACACTGGTGTGTCTCGTAAGTGACTTCAACCCGGGAGCCGTGACAGTGGCCTGGAAGGCAGATGGCAGCCCCGTCAAGGTGGGAGTGGAGACCACCAAACCCTCCAAACAAAGCAACAACAAGTATGCGGCCAGCAGCTACCTGAGCCTGACGCCCGAGCAGTGGAAGTCCCACAGAAGCTACAGCTGCCGGGTCACGCATGAAGGGAGCACCGTGGAGAAGACAGTGGCCCCTGCAGAATGCTCT',functional:true}
};

export function annotateIGLLocusMetadata(){
  (DATA.IGLJ||[]).forEach(segment=>{
    const cassette=cassetteByJ.get(segment.id);
    if(!cassette) return;
    segment.genomicOrder=cassette.genomicOrder;
    segment.genomicOrientation=cassette.orientation;
    segment.iglC=cassette.c;
  });
  (DATA.IGLV||[]).forEach((segment,index)=>{
    if(segment.genomicOrder==null) segment.genomicOrder=index+1;
    if(segment.genomicOrientation==null) segment.genomicOrientation='direct';
  });
}

export function iglCassetteForJ(jSegment){
  return jSegment ? cassetteByJ.get(jSegment.id) || null : null;
}

export function iglConstantForJ(jSegment){
  const cassette=iglCassetteForJ(jSegment);
  const mature=cassette && constantModels[cassette.c];
  if(!mature || !mature.seq) return null;

  return {
    ...mature,
    genomicSeq:mature.seq.slice(3),
    jDonorBases:1,
    cSpliceBases:'GT',
    cSequenceTrim5:0,
    expectedJDonor:'G',
    matureSeq:mature.seq
  };
}

export function iglSelectedConstant(jSegment){
  const model=iglConstantForJ(jSegment);
  return model
    ? {gene:model.gene,allele:model.id,accession:model.accession}
    : null;
}
