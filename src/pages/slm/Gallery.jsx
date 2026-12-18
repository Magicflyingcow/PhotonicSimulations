import React, { useEffect, useRef, useState } from "react";
import { createMask } from "./presets.js";
import { drawMask } from "./display.js";
import { patterns } from "./patterns.js";

function Thumbnail({ id }) {
  const canvas = useRef(null);
  useEffect(() => {
    drawMask(canvas.current, createMask(id, 128));
  }, [id]);
  return <canvas ref={canvas} width="128" height="128" aria-hidden="true" />;
}

export default function Gallery({ preset, choose }) {
  const perPage = 7;
  const count = Math.ceil(patterns.length / perPage);
  const [page, setPage] = useState(0);
  useEffect(() => {
    setPage(Math.floor(patterns.findIndex(([id]) => id === preset) / perPage));
  }, [preset]);

  return (
    <section className="slm-gallery" aria-label="Preset gallery">
      <div className="slm-row">
        <h2>Phase presets</h2>
        <div className="slm-pages">
          <button aria-label="Previous presets" onClick={() => setPage((page + count - 1) % count)}>‹</button>
          <span aria-live="polite">{page + 1} / {count}</span>
          <button aria-label="Next presets" onClick={() => setPage((page + 1) % count)}>›</button>
        </div>
      </div>
      <div className="slm-cards">
        {patterns.slice(page * perPage, (page + 1) * perPage).map(([id, label]) => (
          <button key={id} aria-pressed={preset === id} onClick={() => choose(id)}>
            <Thumbnail id={id} />
            <span>{label}</span>
          </button>
        ))}
      </div>
    </section>
  );
}
