import React from "react";
import { DisplayInfo } from "../components";
import PatientHomeDashboard from "./PatientHomeDashboard";
import { usePersona } from "../context/PersonaContext";
import { useAuth } from "../context/AuthContext";

const Home = () => {
  const { authenticated } = useAuth();
  const { isPatient } = usePersona(); // PersonaProvider should wrap app - hooks must be called unconditionally

  // Fail-closed: no ak@ak.com / patient@* email heuristics. Persona must come from profile.
  const shouldShowPatientDashboard = authenticated && isPatient;

  // Patient-first: /home becomes the MOAT dashboard for the patient persona.
  if (shouldShowPatientDashboard) {
    return <PatientHomeDashboard />;
  }

  // Fallback: legacy dashboard (non-patient personas)
  return <DisplayInfo />;
};

export default Home;
