import React from 'react';
import { FunnelChart, Funnel, Tooltip, LabelList, Cell, ResponsiveContainer } from 'recharts';

const PopulationFunnel = ({ data = [] }) => {
  const rows = Array.isArray(data) ? data : [];
  return (
    <div className="bg-gray-800 p-6 rounded-lg shadow-lg" style={{ height: '400px' }}>
      <h2 className="text-xl font-semibold mb-4">Patient Population Funnel</h2>
      {rows.length === 0 ? (
        <p className="text-sm text-gray-400">MISSING_POPULATION_FUNNEL_DATA: no backend stage counts supplied.</p>
      ) : (
      <ResponsiveContainer width="100%" height="90%">
        <FunnelChart>
          <Tooltip wrapperClassName="bg-gray-700 border-gray-600" />
          <Funnel dataKey="value" data={rows} isAnimationActive>
            {rows.map((entry, index) => (
              <Cell key={`cell-${index}`} fill={entry.fill} />
            ))}
            <LabelList position="right" fill="#fff" stroke="none" dataKey="name" />
          </Funnel>
        </FunnelChart>
      </ResponsiveContainer>
      )}
    </div>
  );
};

export default PopulationFunnel;
