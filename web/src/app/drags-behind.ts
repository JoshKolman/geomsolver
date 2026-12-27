/* **A drag whose moves are slow is made in a worker, and the page shows each frame it solved.**
 *
 * A move is one solve, and its curves traced again where they stand then. Most take a millisecond
 * and are the page's own; a drawing any of whose moves took longer than `HOLD_S` has its drags
 * made by a worker (`drag-work.ts`), so the page is held by none of them: it can be turned and
 * zoomed while a frame is solved, and only the last place the pointer came to is asked for. Till
 * one has moved, what the drawing took to read and solve says which it is. What is shown is always
 * a frame that solved, the last one, and what is left on release is what the worker's drag settled
 * at.
 *
 * Such a drawing is held by the worker as soon as it is known to be one (`SketchView.readBehind`),
 * so a press waits for no reading of it. */
import { handed, ModuleOutbox } from '../core/modules.js';
import type { Sketch } from '../core/model.js';
import type { Document } from '../core/program.js';
import type { DragFrame, DragJob, DragTake } from './drag-work.js';

/** The longest a move may hold the page, in seconds: twenty frames a second. */
export const HOLD_S = 0.05;

/** The worker, as this file uses it: a test hands in a stub. */
export interface DragWorker {
  postMessage(job: DragJob): void;
  terminate(): void;
  onmessage: ((ev: MessageEvent<DragFrame>) => void) | null;
  onerror: ((ev: ErrorEvent) => void) | null;
  onmessageerror: ((ev: MessageEvent) => void) | null;
}

const spawnWorker = (): DragWorker =>
  new Worker(new URL('./mesh-worker.bundle.js', import.meta.url),
    { type: 'module' }) as unknown as DragWorker;

/** A drag in the worker's hands. */
export interface Grip {
  /** Go where `to` says, read when it is asked for: the last one given, where one is being solved. */
  move(to: () => number[]): void;
  /** Go to the last place given, meet the drawing in full there, and say when it is shown. */
  settle(done: () => void): void;
  /** Drop it where it was last shown. */
  end(): void;
}

export class DragsBehind {
  private worker: DragWorker | null = null;
  private outbox = new ModuleOutbox();
  private job = 0;
  /** The text the worker's drawing is of. */
  private text: string | null = null;
  /** The worker is solving: it hears nothing till that is over. */
  private busy = false;
  private hear: ((f: DragFrame) => void) | null = null;
  /** What is known of the drawing in hand, by its structure (`Sketch.topologyKey`): whether its moves
   *  are slow, and whether one has said so. */
  private known: { key: string; slow: boolean; moved: boolean } | null = null;

  /** With no `spawn` (node, a test's view) every drag is the page's. */
  constructor(private readonly spawn: (() => DragWorker) | null =
                typeof Worker === 'undefined' ? null : spawnWorker) {}

  /** This drawing took so long to read and solve: its moves are taken to be as slow till one is made. */
  opened(sk: Sketch, seconds: number): void {
    if (!this.spawn) return;
    const key = sk.topologyKey();
    if (this.known?.key === key && this.known.moved) return;
    this.known = { key, slow: seconds > HOLD_S, moved: false };
  }

  /** The slowest move of a drag of this drawing took so long: whether its moves are the worker's from
   *  here. */
  moved(sk: Sketch, seconds: number): boolean {
    if (!this.spawn) return false;
    const slow = seconds > HOLD_S;
    if (!slow && this.known?.moved && !this.known.slow) return false;      // as it was
    this.known = { key: sk.topologyKey(), slow, moved: true };
    return slow;
  }

  /** Whether this drawing's drags are the worker's. */
  slow(sk: Sketch): boolean {
    return !!this.known?.slow && this.known.key === sk.topologyKey();
  }

  /** Have the worker read this drawing, where its drags are the worker's. */
  hold(doc: Document): void {
    if (!this.slow(doc.sketch) || this.text === doc.text) return;
    if (this.busy) this.drop();
    if (!this.worker) {
      const w = this.spawn!();
      w.onmessage = (ev) => this.receive(ev.data);
      w.onerror = (ev) => this.fail(ev.message || 'the worker making it stopped');
      w.onmessageerror = () => this.fail('the worker making it sent what could not be read');
      this.worker = w;
      this.outbox = new ModuleOutbox();
    }
    this.text = doc.text;
    this.worker.postMessage({ kind: 'drag', id: ++this.job, ask: 'hold', text: doc.text,
                              modules: this.outbox.send(handed(doc.text)) });
  }

  /** Take hold of `take` where the drawing stands, in `branches`: nothing is asked of the worker till
   *  the pointer moves, a press being mostly a click.  `shown` hears each frame, or why there are no
   *  more. */
  take(doc: Document, take: DragTake, branches: Map<string, number>,
       shown: (f: DragFrame) => void): Grip {
    let asked = false, over = false, settling = false;
    let slowest = 0;
    let next: (() => number[]) | null = null;
    let landed: (() => void) | null = null;
    // the worker is free: letting go goes with the last place given, which may be none
    const step = (): void => {
      const to = next?.() ?? null;
      next = null;
      settling = landed !== null;
      const id = ++this.job;
      if (settling) this.post({ kind: 'drag', id, ask: 'settle', to });
      else if (to) this.post({ kind: 'drag', id, ask: 'move', to });
    };
    const heard = (f: DragFrame): void => {
      over = settling || f.error !== undefined;
      if (over) this.hear = null;
      slowest = Math.max(slowest, f.took ?? 0);
      if (settling && f.error === undefined) this.moved(doc.sketch, slowest);
      shown(f);
      if (over) landed?.();
      else step();
    };
    return {
      move: (to) => {
        if (over || landed) return;
        if (!asked) {
          asked = true;
          this.hold(doc);
          this.hear = heard;
          this.worker!.postMessage({ kind: 'drag', id: ++this.job, ask: 'take', take,
                                     x: doc.sketch.getX(), meshedAt: doc.sketch.meshedAt(),
                                     branches: [...branches] });
        }
        next = to;
        if (!this.busy) step();
      },
      settle: (done) => {
        if (!asked || over) return done();
        landed = done;
        if (!this.busy) step();
      },
      end: () => {
        if (over) return;
        over = true;
        if (!asked) return;
        this.hear = null;
        // a solve cannot be asked to end: a worker in one is let go
        if (this.busy) this.drop();
      },
    };
  }

  private post(job: DragJob): void {
    this.busy = true;
    this.worker!.postMessage(job);
  }

  private drop(): void {
    this.worker?.terminate();
    this.worker = null;
    this.text = null;
    this.busy = false;
    this.job += 1;
  }

  /** The worker can make no drag of this drawing: the page makes them. */
  private fail(error: string): void {
    this.drop();
    if (this.known) this.known = { ...this.known, slow: false, moved: true };
    this.hear?.({ id: this.job, error });
  }

  private receive(f: DragFrame): void {
    if (f.error !== undefined) return this.fail(f.error);
    if (f.id !== this.job) return;
    this.busy = false;
    this.hear?.(f);
  }
}
