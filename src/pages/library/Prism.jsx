import React from "react";

const spectrum = ["#bf4932", "#db6831", "#e89926", "#eabb32", "#a8ad4d", "#629469", "#448e90", "#467ca1", "#5369a4", "#775491"];

export default function Prism() {
  return (
    <svg className="library-prism" viewBox="0 0 600 280" fill="none" aria-hidden="true">
      <defs>
        <linearGradient id="glass" x2=".85" y2=".6">
          <stop stopColor="#fffdf7" />
          <stop offset=".45" stopColor="#fbf9ef" stopOpacity=".38" />
          <stop offset="1" stopColor="#bdad93" stopOpacity=".45" />
        </linearGradient>
        <linearGradient id="beam">
          <stop stopColor="#ffebba" stopOpacity="0" />
          <stop offset="1" stopColor="#fffef7" />
        </linearGradient>
        <pattern id="etch" width="3" height="4" patternUnits="userSpaceOnUse" patternTransform="rotate(32)">
          <path d="M0 0v4" stroke="#655338" strokeWidth=".75" />
        </pattern>
        <radialGradient id="shade">
          <stop stopColor="#806e51" stopOpacity=".26" />
          <stop offset="1" stopColor="#806e51" stopOpacity="0" />
        </radialGradient>
      </defs>

      {/* Construction lines and the graduated arc behind the glass. */}
      <g stroke="#997b58" strokeWidth=".75" opacity=".65">
        <path d="M296 6v253M119 228h375M84 125h480" strokeDasharray="4 6" />
        <circle cx="296" cy="134" r="112" />
        <circle cx="296" cy="134" r="119" strokeDasharray="1 5" />
        {Array.from({ length: 120 }, (_, i) => (
          <path key={i} d={i % 5 ? "M296 22v4" : "M296 22v10"} transform={`rotate(${3 * i} 296 134)`} />
        ))}
        <path d="M168 223l-18 32m131-195 24-40m45 204 61 26m-38-59 104 20" />
      </g>
      <ellipse cx="304" cy="225" rx="174" ry="23" fill="url(#shade)" />
      <g stroke="#574d3d" strokeLinejoin="round">
        <path d="M166 228 235 199 453 199 389 228Z" fill="#d6cbb8" />
        <path d="M166 228 235 199 453 199 389 228Z" fill="url(#etch)" opacity=".55" />
        <path d="M166 228 277 41 343 15 235 199Z" fill="#fffdf8" fillOpacity=".75" />
        <path d="M277 41 343 15 453 199 389 228Z" fill="#c3b79e" fillOpacity=".5" />
        <path d="M277 41 343 15 453 199 389 228Z" fill="url(#etch)" opacity=".65" />
        <path d="M166 228 277 41 389 228Z" fill="url(#glass)" strokeWidth="1.5" />
        <path d="M173 224 277 49 382 224Z" stroke="#fffdf8" strokeWidth="2" />
        <path d="M177 222 277 54 378 222Z" strokeWidth=".6" />
        <path d="M279 44 342 19 449 198 389 224" stroke="#fffdf8" strokeWidth="1.5" />
      </g>

      <path d="M0 176 246 109v14L0 190" fill="url(#beam)" />
      <path d="M0 176 246 109M0 190 246 123" stroke="#9c6c3e" strokeWidth=".9" />
      <path d="M0 183 246 116" stroke="#fff" strokeWidth="5" />
      {spectrum.map((color, i) => {
        const y = 106 + i * 3;
        const x = 350 + i * 1.8;
        return (
          <g key={color} fill={color}>
            <path d={`M246 ${109 + i * 1.4} L${x} ${y} l2 3.2 L246 ${110.6 + i * 1.4}Z`} opacity=".6" />
            <path d={`M${x} ${y} L600 ${108 + 15 * i}v15.5 L${x + 1.8} ${y + 3}Z`} opacity=".84" />
            <path d={`M${x} ${y} L600 ${108 + 15 * i}`} stroke={color} strokeWidth="1.2" />
          </g>
        );
      })}
      <path d="M240 116h12m-6-6v12m105 0h16m-8-8v16" stroke="white" strokeWidth="1.5" />
    </svg>
  );
}
