import { useEffect, useRef, useState } from "react";
import { paint } from "./optics.js";

// The active stroke mutates one working copy. Previous masks remain immutable.
export default function useMask(preset, size) {
  const engine = useRef(null);
  const [view, setView] = useState({});
  const [field, setField] = useState(null);
  const [generation, setGeneration] = useState(0);
  useEffect(() => {
    const worker = new Worker(new URL("./compute.worker.js", import.meta.url), { type: "module" });
    const state = { past: [], future: [], busy: true };
    engine.current = state;
    setView({});
    setField(null);

    function compute() {
      state.busy = true;
      state.pending = false;
      worker.postMessage({ size, phase: state.mask });
    }
    function refresh() {
      setView({ mask: state.mask, canUndo: !!state.past.length, canRedo: !!state.future.length });
    }
    // Keep at most one FFT running and one update pending during a fast drag.
    state.changed = () => {
      if (state.frame) return;
      state.frame = requestAnimationFrame(() => {
        state.frame = null;
        refresh();
        if (state.busy) state.pending = true;
        else compute();
      });
    };
    worker.onmessage = ({ data }) => {
      if (data.mask) {
        state.original = state.mask = data.mask;
        refresh();
      }
      setField(data.field);
      state.busy = false;
      if (state.pending) compute();
    };
    worker.postMessage({ preset, size });
    return () => {
      cancelAnimationFrame(state.frame);
      worker.terminate();
      engine.current = null;
    };
  }, [preset, size, generation]);

  function start(point, brush) {
    const state = engine.current;
    if (!state.mask || state.stroke) return;
    state.stroke = { ...brush, start: point, base: state.mask };
    state.future = [];
    state.past.push(state.mask);
    if (state.past.length > 16) state.past.shift();
    state.mask = state.mask.slice();
    move(point);
  }
  function move(point) {
    const state = engine.current;
    if (!state.stroke) return;
    paint(state.mask, size, state.stroke, point);
    state.changed();
  }
  function end() {
    engine.current.stroke = null;
  }
  function navigate(action) {
    const state = engine.current;
    if (!state.mask || state.stroke) return;
    if (action === "reset") {
      if (preset === "random" || preset === "smiley") {
        setGeneration(n => n + 1);
        return;
      }
      state.past = [];
      state.future = [];
      state.mask = state.original;
    } else {
      const [source, target] = action === "undo" ? [state.past, state.future] : [state.future, state.past];
      if (!source.length) return;
      target.push(state.mask);
      state.mask = source.pop();
    }
    state.changed();
  }

  // A resize renders once before the effect switches to the new worker.
  const ready = view.mask?.length === size * size;
  return { view: ready ? view : {}, field: ready ? field : null, start, move, end, navigate };
}
