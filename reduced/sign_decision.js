"use strict";
const original = require("./spider_all_sign.js");
let elementary = 0, exact = 0;

// Every caller here needs just the signs. A zero below is a certified lower
// bound, not a claimed value of the coefficient or an affine endpoint.
function nonnegative(b, word, units) {
    const L = word.length;
    if (L < 2) return true;
    const min = word.charCodeAt(0);
    if (min === 2) {
        const needed = Math.ceil(units ? 2*L/3 : (L+1)/2);
        if (word.charCodeAt(needed-1) === 2) return true;
    }
    const floor = b+1-units;
    if (min+word.charCodeAt(1) <= b+2) {
        let small = 0, j = 0;
        while (j < L && word.charCodeAt(j) < floor) {
            small += word.charCodeAt(j++);
            if (small >= floor) return false;
        }
        if (j < L && min+word.charCodeAt(j) <= b+2) return false;
    }
    let target = false, outside = false;
    for (let j=0; j<L; j++) {
        const v = word.charCodeAt(j);
        if (v === b+1 || v === b+2) target = true;
        else outside = true;
    }
    return !target || (outside && L <= b+units);
}

// Truncated subset support. Repeated labels are collected into binary blocks.
function fitsSupport(b, word, units) {
    const L = word.length, cut = b+2, low = word.charCodeAt(0);
    let support = 1n;
    const mask = (1n << BigInt(cut+1))-1n;
    let twos = 0, singletons = 0, withoutFirst = 1n;
    for (let i=0; i<L;) {
        const v=word.charCodeAt(i);
        if (v>cut) break;
        let j=i+1;
        while (j<L && word.charCodeAt(j)===v) j++;
        if (v===2) twos=j-i;
        if (v>=cut-1) singletons+=j-i;
        let copies=j-i-(i===0 ? 1 : 0);
        for (let block=1; copies>0; block*=2) {
            const take=Math.min(block,copies);
            if (take*v<=cut) withoutFirst |= (withoutFirst << BigInt(take*v)) & mask;
            copies-=take;
        }
        i=j;
    }
    support=withoutFirst;
    if (low<=cut) support |= (support << BigInt(low)) & mask;
    const target=1n << BigInt(cut-1);
    if (units) return 2*twos>=L || (support & target)===0n;
    const both=target | (target<<1n);
    if ((both & support)===0n) return true;
    const second=word.charCodeAt(1);
    if (low < cut-1 && ((both>>BigInt(low)) & withoutFirst)===0n &&
        (L-1)*L*L <= (2*(L-1)-singletons)*(second*L-second+2)) return true;
    // Count labels that can possibly start a hitting prefix. The unrestricted
    // support may count a second copy of the first label, a safe overestimate.
    let eligible=0;
    for (let i=0;i<L;) {
        const v=word.charCodeAt(i);
        if (v>cut) break;
        let j=i+1;
        while (j<L && word.charCodeAt(j)===v) j++;
        if (((both>>BigInt(v)) & support)!==0n) eligible+=j-i;
        i=j;
    }
    const pairs=singletons*(L-1)+(eligible-singletons)*(eligible-1);
    return low*(L+1)*pairs <= (low-1)*(L-1)*L*(L+1+2*twos);
}

function arithmetic(...args) {
    const full = original.arithmetic(...args);
    return (b, word, units, marked) => {
        if (nonnegative(b,word,units) || fitsSupport(b,word,units)) {
            elementary++;
            return [0n,0n];
        }
        exact++;
        return full(b,word,units,marked);
    };
}
process.on("exit", () => console.log(JSON.stringify({elementary,exact})));
module.exports = {...original, arithmetic};
