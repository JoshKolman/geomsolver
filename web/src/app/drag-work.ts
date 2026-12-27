/* A drag's moves made in a worker (`drags-behind.ts`, the page's half): the drawing held there, one
 * thing of it taken hold of, and each move answered with where the drawing then stands. */
import { PlanDrag, PlanSolver } from '../core/decompose.js';
import { Arc, Circle, Point, type Primitive } from '../core/model.js';
import { install, type Handed } from '../core/modules.js';
import { Document } from '../core/program.js';
import { now, RadiusDrag, TurnDrag, type SolveResult } from '../core/system.js';

/** What of a drawing is taken hold of, each thing by its kind and index: a point, from a place on its
 *  view or on the eye's picture plane; a circle's or an arc's rim, from a radius; or a body, turned. */
export type DragTake =
  | { how: 'point'; index: number; at: [number, number]; eye: { az: number; el: number } | null }
  | { how: 'radius'; kind: string; index: number; r: number }
  | { how: 'turn'; body: { kind: string; index: number }[] };

/** What the page asks of the worker, in the order it is asked: hold this drawing; take hold of
 *  something of it where the page's stands; move what is held; let go of it. */
export type DragJob = { kind: 'drag'; id: number } & (
  | { ask: 'hold'; text: string; modules: Handed[] }
  | { ask: 'take'; take: DragTake; x: Float64Array; meshedAt: Float64Array | null;
      branches: [string, number][] }
  | { ask: 'move'; to: number[] }
  | { ask: 'settle'; to: number[] | null });

/** Where the drawing stands after a move, or once it is let go. */
export interface DragFrame {
  id: number;
  x?: Float64Array;
  result?: SolveResult | null;
  /** Each curve's chords there, which the page would trace again to draw (`Curve.take`). */
  curves?: Float64Array[];
  /** Where its meshes were made again, if they were (`Sketch.meshedAt`). */
  meshedAt?: Float64Array | null;
  /** The triangles turned over since the drag began, and the branches it stands in. */
  flips?: number;
  branches?: [string, number][];
  /** What the move took, in seconds: the taking hold too, for the first. */
  took?: number;
  error?: string;
}

/** A drag in hand, whichever it is: `to` is a place, a radius, or a turn. */
export interface HeldDrag {
  move(to: number[]): SolveResult;
  settle(): void;
  end(): void;
  flips(): number;
  branches(): Map<string, number>;
}

const none = { flips: () => 0, branches: () => new Map<string, number>() };

/** Take hold of `take` in `doc`, on `plan` where it is a point's. */
export function held(doc: Document, take: DragTake, plan: PlanSolver): HeldDrag {
  const sk = doc.sketch;
  const named = (e: { kind: string; index: number }): Primitive => {
    const p = doc.entityOf(e);
    if (!p) throw new Error(`the drawing has no ${e.kind} ${e.index}`);
    return p;
  };
  if (take.how === 'point') {
    const p = sk.points[take.index];
    if (!(p instanceof Point)) throw new Error(`the drawing has no point ${take.index}`);
    const d = new PlanDrag(sk, p, ...take.at, null, 0.05, plan, take.eye);
    return { move: ([x, y]) => d.move(x, y), settle: () => d.settle(), end: () => d.end(),
             flips: () => d.flips.length, branches: () => d.branches() };
  }
  if (take.how === 'radius') {
    const d = new RadiusDrag(sk, named(take) as Circle | Arc, take.r);
    return { ...none, move: ([r]) => d.move(r), settle: () => d.settle(), end: () => d.end() };
  }
  const d = new TurnDrag(sk, take.body.map(named));
  return {
    ...none,
    // in space by the eye and two angles, in its plane by the place swept from and to
    move: ([a, b, c, e]) => (d.inSpace ? d.turnSeen({ az: a, el: b }, c, e) : d.sweep([a, b], [c, e])),
    settle: () => d.settle(), end: () => d.end(),
  };
}

export class DragWork {
  private doc: Document | null = null;
  private plan: PlanSolver | null = null;
  private drag: HeldDrag | null = null;
  /** What taking hold took, till the first move is told with it. */
  private taking = 0;

  constructor(private readonly post: (f: DragFrame) => void) {}

  /** Do what is asked: each in turn, a `hold` answering nothing where the drawing was read. */
  receive(job: DragJob): void {
    try {
      if (job.ask === 'hold') return this.hold(job);
      if (job.ask === 'take') return this.take(job);
      if (!this.drag) throw new Error('nothing is held');
      const t0 = now() - this.taking;
      this.taking = 0;
      const result = job.to ? this.drag.move(job.to) : null;
      const [flips, branches] = [this.drag.flips(), [...this.drag.branches()]];
      const sk = this.doc!.sketch;
      let curves = sk.curves.map((c) => c.traced());
      const took = now() - t0;
      if (job.ask === 'settle') {
        this.drag.settle();
        this.drag = null;
        curves = sk.curves.map((c) => c.traced());
      }
      this.post({ id: job.id, x: sk.getX(), meshedAt: sk.meshedAt(), result, flips, branches,
                  took, curves });
    } catch (e) {
      this.post({ id: job.id, error: String(e) });
    }
  }

  private hold(job: Extract<DragJob, { ask: 'hold' }>): void {
    this.drop();
    this.plan?.dispose();
    this.plan = null;
    this.doc?.dispose();
    this.doc = null;
    install(job.modules);
    this.doc = Document.read(job.text);
  }

  private take(job: Extract<DragJob, { ask: 'take' }>): void {
    if (!this.doc) throw new Error('the drawing was not read');
    const t0 = now();
    this.drop();
    const sk = this.doc.sketch;
    if (job.meshedAt) sk.meshAt(job.meshedAt);
    sk.setX(job.x);
    sk.branches = new Map(job.branches);
    this.plan ??= new PlanSolver(sk, true);
    this.drag = held(this.doc, job.take, this.plan);
    this.taking = now() - t0;
  }

  private drop(): void {
    this.drag?.end();
    this.drag = null;
  }
}
