// Independent integer verifier for the rectangle witnesses. Run with Node.js
// and the directory containing the first two rectangle_proposals_*.jsonl files.
"use strict";
const fs = require("node:fs");
const path = require("node:path");
const readline = require("node:readline");
const assert = require("node:assert/strict");
const unit = 1n << 64n;
const ceilDiv = (a, b) => (a + b - 1n) / b;
const cache = new Map();

// All masses have a common arbitrary scale. At the left end of the support
// set the mass to one. Only their ratios enter the normalized probabilities.
function corner(k, L, r) {
    const key = [k, L, r].join(",");
    if (cache.has(key)) return cache.get(key);
    const lower = Math.max(0, r - (L - k)), upper = Math.min(k, r);
    const masses = Array(25).fill(0n), weight = Array(25).fill(0n);
    let low = unit, high = unit, sumHigh = 0n;
    for (let t = lower; t <= upper; t++) {
        if (t <= 24) masses[t] = low;
        sumHigh += high;
        if (t === upper) break;
        const num = BigInt(k-t) * BigInt(r-t);
        const den = BigInt(t+1) * BigInt(L-k-r+t+1);
        if (t >= 32 && num < den) {
            sumHigh += ceilDiv(high*num, den-num);
            break;
        }
        low = low*num/den;
        high = ceilDiv(high*num, den);
    }
    for (let j = Math.max(1,lower); j <= Math.min(24,upper); j++) {
        masses[j] = unit*masses[j]/sumHigh;
        const num = BigInt(9*k-j)*BigInt(9*(L-k)-r+j)*BigInt(L);
        const den = 6n*BigInt(k)*BigInt(L-k)*BigInt(9*L-r);
        weight[j] = unit*num/den;
    }
    const result = {masses, weight};
    if (cache.size >= 50000) cache.clear();
    cache.set(key,result);
    return result;
}

function verifyLeaf(box,rho,r) {
    const [ka,kb,na,nb] = box;
    assert(Number.isSafeInteger(r) && r >= 0 && r%3 === rho && 4*r <= 3*na+rho);
    let payment = 0n;
    for (let q = 0; q < 8; q++) {
        const ks = ka === kb ? [ka-q] : [ka-q,kb-q];
        const ls = [...new Set([na,nb])].map(n => n+(rho-r)/3);
        const corners = [];
        for (const k of ks) for (const L of ls) {
            if (k <= 0 || k >= L) return false;
            corners.push(corner(k,L,r));
        }
        for (const j of [3*q+1,3*q+2]) {
            let prob = unit, w = 2n*unit;
            for (const c of corners) {
                if (c.masses[j] < prob) prob = c.masses[j];
                if (c.weight[j] < w) w = c.weight[j];
            }
            payment += prob*w;
        }
        if (payment > unit*unit) return true;
    }
    return false;
}

async function main(dir) {
    const intervals = new Map();
    let count = 0;
    for (const [first,last] of [[53,200],[201,400]]) {
        const file = path.join(dir,`rectangle_proposals_${first}_${last}.jsonl`);
        const lines = readline.createInterface({input:fs.createReadStream(file),crlfDelay:Infinity});
        for await (const line of lines) {
            const row = JSON.parse(line);
            if (row.kind !== "accepted") continue;
            const [ka,kb,na,nb] = row.active;
            assert(row.active.length === 4 && row.active.every(Number.isSafeInteger));
            assert([0,1,2].includes(row.rho));
            assert(first <= ka && ka <= kb && kb <= last && 0 <= na && na <= nb && nb <= 3*last*last+last-1);
            assert(verifyLeaf(row.active,row.rho,row.s), "Unproved rectangle " + row.id);
            for (let k = ka; k <= kb; k++) {
                const id = 3*k+row.rho;
                if (!intervals.has(id)) intervals.set(id,[]);
                intervals.get(id).push([na,nb]);
            }
            count++;
        }
        console.log("Through K =",last,", verified leaves =",count);
    }
    let covered = 0n;
    for (let k = 53; k <= 400; k++) for (let rho = 0; rho < 3; rho++) {
        const begin = 2*k+1, end = 3*k*k+k-1;
        let next = begin;
        for (const [left,right] of intervals.get(3*k+rho).sort((a,b)=>a[0]-b[0])) {
            if (next > end) break;
            assert(left <= next, "Gap at " + [k,rho,next]);
            next = Math.max(next,right+1);
        }
        assert(next > end);
        covered += BigInt(end-begin+1);
    }
    assert.equal(count,289567);
    assert.equal(covered,192049020n);
    console.log(JSON.stringify({rectangles:count,integerParameters:String(covered),scaleBits:64}));
}
main(process.argv[2]).catch(error => {console.error(error);process.exitCode=1;});
