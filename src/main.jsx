import React from "react";
import ReactDOM from "react-dom/client";
import { createHashRouter, RouterProvider } from "react-router-dom";
import Nirs from "./pages/Nirs.jsx";
import RetinalOct from "./pages/RetinalOct.jsx";
import IndexPage from "./pages/Index.jsx";
import FtirSimulator from "./pages/FtirSimulator.jsx";
import FourierConcepts from "./pages/FourierConcepts.jsx";
import PmtSimulator from "./pages/PmtSimulator.jsx";
import PmtPhotonCounting from "./pages/PmtPhotonCounting.jsx";
import PhotonCountingLinearity from "./pages/PhotonCountingLinearity.jsx";
import ProfileSensor from "./pages/ProfileSensor.jsx";
import LcosSlmDemo from "./pages/LcosSlmDemo.jsx";
import CommonEquations from "./pages/CommonEquations.jsx";
import PetCoincidence from "./pages/PetCoincidence.jsx";
import Rangefinder from "./pages/Rangefinder.jsx";
import DetectorComparison from "./pages/ReflectanceLab.jsx";
import Microspectrometer from "./pages/Microspectrometer.jsx";
import "./index.css";

const router = createHashRouter([
  {
    path: "/",
    element: <IndexPage />,
  },
  {
    path: "/nirs",
    element: <Nirs />,
  },
  {
    path: "/oct",
    element: <RetinalOct />,
  },
  {
    path: "/ftir",
    element: <FtirSimulator />,
  },
  {
    path: "/ftir/fourier-insight",
    element: <FourierConcepts />,
  },
  {
    path: "/pmt",
    element: <PmtSimulator />,
  },
  {
    path: "/pmt-photon-counting",
    element: <PmtPhotonCounting />,
  },
  {
    path: "/photon-counting-linearity",
    element: <PhotonCountingLinearity />,
  },
  {
    path: "/profile-sensor",
    element: <ProfileSensor />,
  },
  {
    path: "/lcos-slm",
    element: <LcosSlmDemo />,
  },
  {
    path: "/common-equations",
    element: <CommonEquations />,
  },
  {
    path: "/medical-imaging",
    element: <PetCoincidence />,
  },
  {
    path: "/pet-coincidence",
    element: <PetCoincidence />,
  },
  {
    path: "/rangefinder",
    element: <Rangefinder />,
  },
  {
    path: "/detector-comparison",
    element: <DetectorComparison />,
  },
  {
    path: "/reflectance-lab",
    element: <DetectorComparison />,
  },
  {
    path: "/microspectrometer",
    element: <Microspectrometer />,
  },
]);

ReactDOM.createRoot(document.getElementById("root")).render(
  <React.StrictMode>
    <RouterProvider router={router} />
  </React.StrictMode>
);
