import React, { useLayoutEffect, useMemo, useRef, useState } from "react";
import { createFrame, displacement, sampleFrame } from "./sensor";
import { paintField, paintProfile, ramp } from "./draw";

function Reading({ name, value, className }) {
  return <div className={className}><dt>{name}</dt><dd ref={value}>—</dd></div>;
}

export default function Field({ source, size, smooth, bands, scale, playing, motion, position }) {
  const field = useRef(null);
  const scroll = useRef(null);
  const horizontal = useRef(null);
  const vertical = useRef(null);
  const pixel = useRef(null);
  const column = useRef(null);
  const row = useRef(null);
  const drag = useRef(null);
  const redraw = useRef(null);
  const base = useRef({ x: 0, y: 0 });
  const phase = useRef({ x: 0, y: 0 });
  const [selected, setCursor] = useState({ x: size / 2, y: size / 2 });
  const cursor = useMemo(() => ({
    x: Math.min(size - 1, selected.x),
    y: Math.min(size - 1, selected.y),
  }), [selected, size]);
  const frame = useMemo(() => createFrame(size), [size]);
  const fieldImage = useMemo(() => new ImageData(size, size), [size]);
  const { xHz, yHz, xAmount, yAmount } = motion;
  const moving = playing && ((xHz > 0 && xAmount > 0) || (yHz > 0 && yAmount > 0));

  useLayoutEffect(() => {
    const container = scroll.current;
    const fit = () => {
      // Preserve touch scrolling when a fixed magnification exceeds the panel.
      const overflow = container.scrollWidth > container.clientWidth || container.scrollHeight > container.clientHeight;
      field.current.style.touchAction = overflow ? "auto" : "none";
    };
    const observer = new ResizeObserver(fit);
    observer.observe(container);
    fit();
    return () => observer.disconnect();
  }, [scale, size]);

  useLayoutEffect(() => {
    const ctx = field.current.getContext("2d");
    const xChart = horizontal.current.getContext("2d");
    const yChart = vertical.current.getContext("2d");
    let lastReading = -Infinity;

    const draw = () => {
      const x = displacement(phase.current.x, xHz, xAmount, size);
      const y = displacement(phase.current.y, yHz, yAmount, size);
      sampleFrame(source, frame, base.current.x + x, base.current.y + y, smooth);
      paintField(ctx, fieldImage, frame.pixels);
      paintProfile(xChart, frame.columns, cursor.x, false, bands);
      paintProfile(yChart, frame.rows, cursor.y, true, bands);
      position.current?.setAttribute("transform", `translate(${50 * x / size} ${50 * y / size})`);

      const now = performance.now();
      if (!moving || drag.current || now - lastReading >= 100) {
        column.current.textContent = frame.columns[cursor.x].toFixed(2);
        row.current.textContent = frame.rows[cursor.y].toFixed(2);
        pixel.current.textContent = frame.pixels[cursor.y * size + cursor.x].toFixed(3);
        lastReading = now;
      }
    };
    redraw.current = draw;
    draw();
    return () => { redraw.current = null; };
  }, [source, frame, fieldImage, cursor, bands, smooth, size, xHz, yHz, xAmount, yAmount, moving, position]);

  useLayoutEffect(() => {
    if (!moving) return;
    let request;
    let last = performance.now();
    function animate(time) {
      const delta = Math.max(0, time - last) / 1000;
      last = time;
      phase.current.x += 2 * Math.PI * xHz * delta;
      phase.current.y += 2 * Math.PI * yHz * delta;
      redraw.current();
      request = requestAnimationFrame(animate);
    }
    function visibility() {
      cancelAnimationFrame(request);
      last = performance.now();
      if (!document.hidden) request = requestAnimationFrame(animate);
    }
    visibility();
    document.addEventListener("visibilitychange", visibility);
    return () => {
      cancelAnimationFrame(request);
      document.removeEventListener("visibilitychange", visibility);
    };
  }, [moving, xHz, yHz]);

  function inspect(event) {
    const rect = field.current.getBoundingClientRect();
    const index = ratio => Math.min(size - 1, Math.max(0, Math.floor(ratio * size)));
    const x = index((event.clientX - rect.left) / rect.width);
    const y = index((event.clientY - rect.top) / rect.height);
    if (x !== cursor.x || y !== cursor.y) setCursor({ x, y });
  }

  function startPan(event) {
    if (event.button !== 0 || !event.isPrimary) return;
    inspect(event);
    event.currentTarget.setPointerCapture(event.pointerId);
    drag.current = { id: event.pointerId, startX: event.clientX, startY: event.clientY, ...base.current };
  }

  function move(event) {
    const pan = drag.current;
    if (!pan) return inspect(event);
    if (pan.id !== event.pointerId) return;
    const ratio = size / field.current.getBoundingClientRect().width;
    base.current.x = pan.x - (event.clientX - pan.startX) * ratio;
    base.current.y = pan.y - (event.clientY - pan.startY) * ratio;
    redraw.current();
  }

  function nudge(event) {
    const delta = { ArrowUp: [0, -1], ArrowDown: [0, 1], ArrowLeft: [-1, 0], ArrowRight: [1, 0] }[event.key];
    if (!delta) return;
    event.preventDefault();
    const [dx, dy] = delta;
    if (event.shiftKey) {
      base.current.x -= dx;
      base.current.y -= dy;
      redraw.current();
    } else {
      const bound = i => Math.min(size - 1, Math.max(0, i));
      setCursor({ x: bound(cursor.x + dx), y: bound(cursor.y + dy) });
    }
  }

  function centre() {
    base.current = { x: 0, y: 0 };
    phase.current = { x: 0, y: 0 };
    setCursor({ x: size / 2, y: size / 2 });
  }

  return (
    <section className="ps-figure" aria-label="Speckle intensity and projections">
      <div className="ps-plate">
        <div className="ps-key">
          <span className="ps-status" data-moving={moving}>{moving ? "Moving" : playing ? "Static" : "Paused"} · {size} × {size} px</span>
          <span className="ps-ramp" title="Relative intensity">0 <i style={{ background: ramp }} /> 1</span>
        </div>
        <div className="ps-scroll" ref={scroll}>
          <div className="ps-matrix" style={scale === "fit" ? undefined : { width: size * scale * 1.25 + 10 }}>
            <div className="ps-image">
              <canvas ref={field} width={size} height={size} tabIndex={0}
                aria-label="Speckle field. Arrow keys select a pixel. Shift and arrow keys pan the pattern."
                onKeyDown={nudge} onPointerDown={startPan} onPointerMove={move}
                onLostPointerCapture={() => { drag.current = null; }} />
              <div className="ps-probe" style={{
                left: `${100 * (cursor.x + 0.5) / size}%`,
                top: `${100 * (cursor.y + 0.5) / size}%`,
              }} />
            </div>
            <canvas ref={vertical} width="300" height="1200" aria-label="Y profile of row sums" />
            <canvas ref={horizontal} width="1200" height="300" aria-label="X profile of column sums" />
            <button className="ps-centre" onClick={centre} aria-label="Centre view" title="Centre view">
              <svg viewBox="0 0 32 32" aria-hidden="true"><circle cx="16" cy="16" r="10" /><circle cx="16" cy="16" r="2" /><path d="M16 2v7m0 14v7M2 16h7m14 0h7" /></svg>
              <span>Centre</span>
            </button>
          </div>
        </div>
        <div className="ps-guide">
          <span><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M12 2v20M2 12h20M9 5l3-3 3 3m0 14-3 3-3-3M5 9l-3 3 3 3m14 0 3-3-3-3"/></svg>Drag to pan</span>
          <span>Point or tap to inspect</span>
        </div>
      </div>
      <dl className="ps-readings">
        <Reading name={<>Pixel ({cursor.x}, {cursor.y})</>} value={pixel} />
        <Reading className="ps-x" name="Column sum" value={column} />
        <Reading className="ps-y" name="Row sum" value={row} />
      </dl>
    </section>
  );
}
