import test from 'node:test';
import assert from 'node:assert/strict';
import { loadGermlineData, DATA } from '../src/biology/germline.js';
import {
  annotateIGLLocusMetadata, iglCassetteForJ, iglConstantForJ
} from '../src/biology/igl.js';
import {
  initLambdaGenome, applyKappaRearrangement, applyLambdaRearrangement
} from '../src/biology/light-genome.js';
import { getSegmentPool } from '../src/ui/segment-pool.js';

test('light-chain editing consumes the used J and retains only downstream choices',()=>{
  loadGermlineData();
  annotateIGLLocusMetadata();
  const genome=initLambdaGenome();
  const used=genome.j[0];
  const v=genome.v[0];
  const choicesBefore=getSegmentPool('IGLJ','hard',{step:0,sel:{},lambdaGenome:genome},'IGL');
  assert.ok(choicesBefore.some(segment=>segment.id===used.id));

  assert.equal(applyLambdaRearrangement(genome,v,used),'deletion');
  const choicesAfter=getSegmentPool('IGLJ','hard',{step:0,sel:{},lambdaGenome:genome},'IGL');
  assert.ok(!choicesAfter.some(segment=>segment.id===used.id));
  assert.ok(choicesAfter.every(segment=>segment.genomicOrder>used.genomicOrder));
});

test('lambda J segments resolve to their paired constant reference',()=>{
  loadGermlineData();
  annotateIGLLocusMetadata();
  const jSegment=DATA.IGLJ.find(segment=>segment.id==='IGLJ1');
  assert.equal(iglCassetteForJ(jSegment).c,'IGLC1');
  assert.equal(iglConstantForJ(jSegment).gene,'IGLC1');
});

test('inversion preserves downstream V segments and flips their orientation',()=>{
  const genome={
    v:[
      {id:'V1',originalOrder:1,originalOrientation:'opposite',currentOrientation:'opposite'},
      {id:'V2',originalOrder:2,originalOrientation:'direct',currentOrientation:'direct'}
    ],
    j:[{id:'J1',genomicOrder:1}],
    usedJ:[],
    history:[]
  };
  assert.equal(applyKappaRearrangement(genome,genome.v[0],genome.j[0]),'inversion');
  assert.deepEqual(genome.v.map(segment=>segment.id),['V2']);
  assert.equal(genome.v[0].currentOrientation,'opposite');
});
