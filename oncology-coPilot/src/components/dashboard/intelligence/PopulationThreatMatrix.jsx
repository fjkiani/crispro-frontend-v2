import React from 'react';
import { BarChart, Bar, XAxis, YAxis, CartesianGrid, Tooltip, ResponsiveContainer } from 'recharts';

const PopulationThreatMatrix = ({ data }) => {
  const rows = Array.isArray(data) ? data : [];
  const chartData = rows.map((r) => ({
    name: r.name || r.gene || '—',
    value: Number(r.value ?? r.count ?? r.frequency ?? 0) || 0,
  }));

  return (
    <div className="bg-gray-800 p-6 rounded-lg shadow-lg" style={{ height: '400px' }} data-testid="population-threat-matrix">
      <h2 className="text-xl font-semibold mb-4">Population-Wide Threat Matrix</h2>
      {chartData.length === 0 ? (
        <p className="text-sm text-gray-400">No mutation frequency data in the live EMR cohort.</p>
      ) : (
        <ResponsiveContainer width="100%" height="90%">
          <BarChart data={chartData} layout="horizontal" margin={{ top: 20, right: 30, left: 20, bottom: 5 }}>
            <CartesianGrid strokeDasharray="3 3" stroke="#4a5568" />
            <XAxis type="category" dataKey="name" stroke="#a0aec0" />
            <YAxis type="number" stroke="#a0aec0" />
            <Tooltip wrapperClassName="bg-gray-700 border-gray-600" cursor={{ fill: 'rgba(128, 128, 128, 0.1)' }} />
            <Bar dataKey="value" fill="#be185d" isAnimationActive />
          </BarChart>
        </ResponsiveContainer>
      )}
    </div>
  );
};

export default PopulationThreatMatrix;
