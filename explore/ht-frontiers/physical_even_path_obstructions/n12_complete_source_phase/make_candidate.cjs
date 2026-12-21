#!/usr/bin/env node
const fs=require('node:fs'), crypto=require('node:crypto'),path=require('node:path');
const [src,out]=process.argv.slice(2);
if(!src||!out)throw 'usage: node make_candidate.cjs FROZEN_T1_SCORER OUTPUT';
const data=fs.readFileSync(src),h=crypto.createHash('sha256').update(data).digest('hex');
if(h!=='0389bc5369583e52a66992bc83e6efe087c00d1c9df7d4730f05d1e94285aad1')throw 'T1 source SHA';
const tail=fs.readFileSync(path.join(__dirname,'r2_suffix.cjs'),'utf8');
const prefix=data.toString().split(/^const fs=require/m)[0];
fs.writeFileSync(out,prefix+tail);
