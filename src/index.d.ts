/** Also the types of `te-browser/core`, which is the same without the CoMSA format. */
export interface TrackConfig {
  type?: string; name?: string; features?: object[]; url?: string; file?: File; text?: string; height?: number; hidden?: boolean;
  [option: string]: unknown;
}
export interface BrowserConfig {
  alignment?: { url?: string; file?: File; text?: string; bytes?: Uint8Array; name?: string; format?: string; family?: string };
  consensus?: string;
  name?: string;
  tracks?: TrackConfig[];
  msa?: Record<string, unknown>;
  insertions?: number;
  crosshair?: boolean;
  openFiles?: boolean;
}
export class Track {
  constructor(config: TrackConfig, browser: TEBrowser);
  name: string;
  hidden: boolean;
  [member: string]: any;
}
export class FeatureTrack extends Track {}
export class TEBrowser {
  tracks: Track[];
  /** Consensus positions on screen, 1-based and inclusive. */
  readonly range: [number, number];
  load(config?: BrowserConfig): Promise<this>;
  setRange(from: number, to: number): void;
  zoom(factor: number): void;
  addTrack(config: TrackConfig): Promise<Track>;
  removeTrack(track: Track): void;
  moveTrack(track: Track, before?: Track): void;
  setHidden(track: Track, hidden?: boolean): void;
  openFiles(files: Iterable<File>): Promise<void>;
  toSVG(options?: { full?: boolean }): string;
  toPNG(options?: { full?: boolean; scale?: number }): Promise<Blob>;
  destroy(): void;
}
export function createBrowser(container: HTMLElement, config: BrowserConfig): Promise<TEBrowser>;
/** Tracks from the Dfam API's records. */
export function dfamTracks(records: {
  codingSequences?: object[] | null; tandemRepeats?: object[] | null; selfAlignments?: object[] | null; relationships?: object[] | null; proteins?: object[] | null;
}): TrackConfig[];
export function registerTrack(type: string, constructor: new (config: any, browser: any) => Track): void;
export function registerAlignmentFormat(format: object): void;
export function parseStockholm(text: string): any;
export function parseAlignedFasta(text: string, name?: string): any;
export function parseBed(text: string): any;
export class Msa { constructor(...args: any[]); [member: string]: any }
