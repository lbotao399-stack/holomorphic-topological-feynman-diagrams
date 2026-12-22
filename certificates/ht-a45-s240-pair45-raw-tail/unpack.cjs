const fs=require('node:fs'),assert=require('node:assert/strict');
assert.equal(process.argv.length,3,'usage: node unpack-paired.cjs ENTRY45.lzw16.b64');
const packed=fs.readFileSync(process.argv[2],'ascii').replace(/\s/g,'');
assert.equal(packed.length,77844);
const codes=Buffer.from(packed,'base64');assert.equal(codes.length%2,0);
let dict=[],previous='',out=[];
for(let i=0;i<codes.length;i+=2){
 const n=codes.readUInt16LE(i);
 if(n===256){dict=[];previous='';continue;}
 const v=n<256?String.fromCharCode(n):dict[n-257]??(n===dict.length+257&&previous?previous+previous[0]:null);assert.notEqual(v,null);
 if(previous)dict.push(previous+v[0]);out.push(v);previous=v;
}
const raw=out.join('');assert.equal(Buffer.byteLength(raw,'ascii'),134841);assert.equal(raw.split('\n').length,64);process.stdout.write(raw);
