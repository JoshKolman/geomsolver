/* **What conflicts in a drawing that does not solve is looked for in a worker**: the smallest set of
 * statements that cannot hold together takes tens to hundreds of solves to find, seconds on a large
 * drawing, and no edit is held for it.
 *
 * The page's diagnosis says only that a search is called for (`Diagnosis.searching`).  A worker
 * holding its own copy of the core elaborates the same text, takes the page's parameter values,
 * searches to the end, and names the statements it found; the page reads its drawing again with
 * them (`diagnose(…, { found })`), so what is said and coloured is the core's one diagnosis.
 *
 * Asked where the claims are (`SketchView.readBehind`).  A job is one drawing's, its text and where it
 * stands: anything else is a new job, and an old job's answer is ignored. */
import { handed, ModuleOutbox, type Handed } from '../core/modules.js';
import type { FoundConflict } from '../core/diagnose.js';
import type { Document } from '../core/program.js';
import { samePose } from './claim-judging.js';

/** What the page asks of the worker: what conflicts in one drawing. */
export interface ConflictJob {
  kind: 'conflicts';
  id: number;
  text: string;
  /** The modules the text reaches (`ModuleOutbox`). */
  modules: Handed[];
  /** The page's parameter values: the worker's drawing is this one, not a fresh solve. */
  x: Float64Array;
  /** Where the page's meshes were made again, if they were (`Sketch.meshedAt`). */
  meshedAt: Float64Array | null;
  /** Whether the pose is a solve's answer (`DiagnoseOptions.settled`). */
  settled: boolean;
}

/** What the worker hands back: what the search came to (`FoundConflict`), its constraints as the text
 *  says them (`Document.said`) and its turns by their points, whose numbers are the text's; or why there
 *  is no answer. */
export interface ConflictFrame {
  id: number;
  found?: {
    rows: string[] | null;
    turns: FoundConflict['turns'];
    outOfReach?: [string, string][];
    negative?: string[];
  };
  error?: string;
}

/** The worker, as this file uses it: a test hands in a stub. */
export interface ConflictWorker {
  postMessage(job: ConflictJob): void;
  terminate(): void;
  onmessage: ((ev: MessageEvent<ConflictFrame>) => void) | null;
  onerror: ((ev: ErrorEvent) => void) | null;
  onmessageerror: ((ev: MessageEvent) => void) | null;
}

const spawnWorker = (): ConflictWorker =>
  new Worker(new URL('./mesh-worker.bundle.js', import.meta.url),
    { type: 'module' }) as unknown as ConflictWorker;

export class ConflictSearch {
  private worker: ConflictWorker | null = null;
  private outbox = new ModuleOutbox();
  private job = 0;
  /** A search is running: a worker in one hears nothing till it is over. */
  private busy = false;
  /** The drawing the job in hand (or its answer) is of. */
  private of: { text: string; x: Float64Array } | null = null;
  /** What was found of it, once it is here. */
  private found: FoundConflict | null = null;

  /** `told` hears what was found and the pose it was found at, `failed` why nothing could be asked. */
  constructor(private readonly told: (found: FoundConflict, x: Float64Array) => void,
              private readonly failed: (why: string) => void,
              private readonly spawn: (() => ConflictWorker) | null =
                typeof Worker === 'undefined' ? null : spawnWorker) {}

  /** Whether there is a worker to search: without one (node, a test's view) the page's own
   *  diagnosis does. */
  get able(): boolean { return this.spawn !== null; }

  /** Look for what conflicts in this document at the pose it stands in, unless that is being looked
   *  for; found already, it is told again. */
  start(doc: Document, settled: boolean): void {
    if (!this.spawn) return;
    const x = doc.sketch.getX();
    if (this.of && this.of.text === doc.text && samePose(this.of.x, x)) {
      if (this.found) this.told(this.found, x);
      return;
    }
    this.stop();
    this.of = { text: doc.text, x };
    if (!this.worker) {
      const w = this.spawn();
      w.onerror = (ev) => this.fail(ev.message || 'the worker looking for it stopped');
      w.onmessageerror = () => this.fail('the worker looking for it sent what could not be read');
      this.worker = w;
      this.outbox = new ModuleOutbox();
    }
    const w = this.worker;
    w.onmessage = (ev) => this.receive(ev.data, doc);
    this.busy = true;
    w.postMessage({ kind: 'conflicts', id: ++this.job, text: doc.text,
                    modules: this.outbox.send(handed(doc.text)), x,
                    meshedAt: doc.sketch.meshedAt(), settled });
  }

  /** The drawing asked of is no longer the one shown, or has nothing to look for.  A search cannot be
   *  asked to end, so a worker in one is let go, and the next job makes another. */
  stop(): void {
    this.of = null;
    this.found = null;
    this.job += 1;
    if (this.busy) this.drop();
  }

  private drop(): void {
    this.worker?.terminate();
    this.worker = null;
    this.busy = false;
  }

  private fail(why: string): void {
    this.drop();
    this.of = null;                   // the next edit asks again
    this.failed(`what conflicts was not looked for: ${why}`);
  }

  private receive(f: ConflictFrame, doc: Document): void {
    if (f.id !== this.job || !this.of) return;
    this.busy = false;
    if (f.error !== undefined || !f.found) return this.fail(f.error ?? 'no answer');
    const ids = new Map([...doc.said()].map(([id, said]) => [said, id]));
    const { rows, turns, outOfReach = [], negative = [] } = f.found;
    if ([...rows ?? [], ...outOfReach.map(([said]) => said), ...negative].some((s) => !ids.has(s))) {
      return this.fail('the worker\'s drawing does not state what the page\'s does');
    }
    const id = (said: string): number => ids.get(said)!;
    this.found = { rows: rows?.map(id) ?? null, turns,
                   outOfReach: outOfReach.map(([said, why]) => [id(said), why]),
                   negative: negative.map(id) };
    this.told(this.found, this.of.x);
  }
}
