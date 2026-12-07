#!/usr/bin/env node
// The browser build against the native one. The native CLI builds a small inverted index from
// tests/test_files_in and queries it with each of those genomes; the wasm32 web package then runs the
// same queries through SketchlibData, as sparrowhawk's Taxonomic ID tab calls it, and must rank the
// matches as the native counts do. Only Node built-ins are used:
//
//   cargo build --locked
//   wasm-pack build --target web --release --out-dir target/wasm-test/pkg --out-name index
//   node tests/wasm/sketchlib.mjs --package target/wasm-test/pkg --sketchlib target/debug/sketchlib
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { mkdtempSync, readFileSync, rmSync } from "node:fs";
import { tmpdir } from "node:os";
import { basename, dirname, join, resolve } from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";
import { parseArgs } from "node:util";

const INPUTS = resolve(dirname(fileURLToPath(import.meta.url)), "..", "test_files_in");
const KMER = 17;
const SKETCH_SIZE = 50;

const { values } = parseArgs({
    options: {
        package: { type: "string" },
        sketchlib: { type: "string" },
        verbose: { type: "boolean", default: false },
    },
});
assert.ok(values.package && values.sketchlib,
    "Pass --package DIR (the wasm32 web package) and --sketchlib BIN (the native CLI).");
// The package logs every query to the console
if (!values.verbose) for (const level of ["log", "info", "warn", "debug"]) console[level] = () => {};

// A browser File, as the package reads it: through slice() and a worker's FileReaderSync
class LocalFile {
    constructor(name, bytes) { this.name = name; this.bytes = bytes; this.size = bytes.length; }
    slice(start = 0, end = this.size) { return new LocalFile(this.name, this.bytes.subarray(start, end)); }
}
globalThis.FileReaderSync = class {
    readAsArrayBuffer(blob) { return Uint8Array.from(blob.bytes).buffer; }
};
const fileFrom = (path, name = basename(path)) => new LocalFile(name, readFileSync(path));

const work = mkdtempSync(join(tmpdir(), "sketchlib-wasm-"));
try {
    // Native: the index, and each genome's count of matching bins against every indexed one
    const native = (...args) =>
        execFileSync(resolve(values.sketchlib), args, { cwd: INPUTS, encoding: "utf8" });
    const index = join(work, "index");
    native("inverted", "build", "-f", "rfile.txt", "--metadata", "metadata.txt",
        "-k", `${KMER}`, "-s", `${SKETCH_SIZE}`, "--no-write-skq", "-o", index);
    native("inverted", "query", `${index}.ski`, "-f", "rfile.txt", "-o", join(work, "counts.tsv"));
    // One column per indexed genome, in index order, headed "name;metadata"; one row per query
    const [header, ...rows] = readFileSync(join(work, "counts.tsv"), "utf8").trim().split("\n")
        .map((line) => line.split("\t"));
    const metadata = header.slice(1).map((column) => column.slice(column.indexOf(";") + 1));
    const files = new Map(readFileSync(join(INPUTS, "rfile.txt"), "utf8").trim().split("\n")
        .map((line) => line.split("\t")));

    // Browser: SketchlibData, at the Taxonomic ID tab's defaults, returning every match
    const root = resolve(values.package);
    const api = await import(pathToFileURL(join(root, "index.js")).href);
    await api.default({ module_or_path: readFileSync(join(root, "index_bg.wasm")) });
    const data = api.SketchlibData.new(fileFrom(`${index}.ski`));
    const identify = (file) => {
        data.query(file, null, 1, 5, 20);
        return JSON.parse(data.get_ani(metadata.length));
    };

    for (const [query, ...counts] of rows) {
        // By count, then index order; tied counts share a rank
        const order = counts.map((count, i) => [Number(count), i]).sort((a, b) => b[0] - a[0] || a[1] - b[1]);
        const ranks = [];
        order.forEach(([count], i) => ranks.push(i === 0 ? 1 : ranks[i - 1] + (count === order[i - 1][0] ? 0 : 1)));
        const file = join(INPUTS, files.get(query));
        const result = identify(fileFrom(file));
        assert.deepEqual(result.metadata, order.map(([, i]) => metadata[i]), `${query}: the order of the matches`);
        assert.deepEqual(result.ranks, ranks, `${query}: the ranks`);
        order.forEach(([count], i) => {
            const ani = result.ani[i];
            const expected = count === SKETCH_SIZE ? ani === 1 : count === 0 ? ani === 0 : ani > 0 && ani < 1;
            assert.ok(expected && (i === 0 || ani <= result.ani[i - 1]), `${query}: ANI ${ani} for ${count} bins`);
        });
        // The format and compression are told by the contents, never by the file name
        assert.deepEqual(identify(fileFrom(file, `${query}.fna`)), result, `${query}: named .fna`);
    }
    process.stdout.write(`PASS sketchlib wasm32: ${rows.length} queries rank as the native ones\n`);
} finally {
    rmSync(work, { recursive: true, force: true });
}
