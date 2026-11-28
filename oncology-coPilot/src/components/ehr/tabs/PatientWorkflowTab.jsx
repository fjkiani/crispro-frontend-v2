import React, { useCallback, useEffect, useState } from 'react';
import KanbanBoard from '../../KanbanBoard';
import { apiGet, apiPost } from '../../../lib/patientApi';

export const WORKFLOW_COLUMNS = [
    { id: 'review_required', title: 'Review Required' },
    { id: 'contacting_site', title: 'Contacting Site' },
    { id: 'applied', title: 'Applied' },
    { id: 'discarded', title: 'Discarded' },
];

function stateToTasks(data) {
    const tasks = [];
    if (!data || typeof data !== 'object') return tasks;
    const state = data.state && typeof data.state === 'object' ? data.state : data;
    WORKFLOW_COLUMNS.forEach(({ id }) => {
        const bucket = state[id];
        if (!Array.isArray(bucket)) return;
        bucket.forEach((t) => {
            tasks.push({
                id: t.nct_id,
                columnId: id,
                content: t.title || t.nct_id,
                details: t.llm_assessment?.summary || t.notes || 'No summary',
                trial: t,
            });
        });
    });
    return tasks;
}

/**
 * Workflow kanban backed by GET /api/workflow/state and POST /api/workflow/move.
 * The tab owns its state so it is accurate whenever it is opened.
 */
const PatientWorkflowTab = ({ refreshKey = 0 }) => {
    const [tasks, setTasks] = useState([]);
    const [error, setError] = useState(null);
    const [loading, setLoading] = useState(true);

    const load = useCallback(async () => {
        setLoading(true);
        setError(null);
        try {
            const data = await apiGet('/api/workflow/state');
            setTasks(stateToTasks(data));
        } catch (e) {
            setError(`Could not load workflow: ${e.message}`);
        } finally {
            setLoading(false);
        }
    }, []);

    useEffect(() => {
        load();
    }, [load, refreshKey]);

    const handleTaskMove = useCallback(async (active, over) => {
        const activeId = active.id;
        const overId = over.id;
        const column = WORKFLOW_COLUMNS.find((c) => c.id === overId);
        const overTask = tasks.find((t) => t.id === overId);
        const newStatus = column?.id || overTask?.columnId;
        if (!newStatus) return;

        setTasks((prev) => prev.map((t) => (t.id === activeId ? { ...t, columnId: newStatus } : t)));
        try {
            await apiPost('/api/workflow/move', { nct_id: activeId, to_status: newStatus });
        } catch (e) {
            setError(`Move failed: ${e.message}`);
            load();
        }
    }, [tasks, load]);

    return (
        <div>
            {error && (
                <div className="mb-2 p-2 text-sm text-red-700 bg-red-50 border border-red-200 rounded">
                    {error} <button className="underline ml-2" onClick={load}>Retry</button>
                </div>
            )}
            {loading && tasks.length === 0 && <div className="p-2 text-sm text-gray-500">Loading workflow…</div>}
            <div className="h-[600px] border border-gray-200 rounded-lg p-4 bg-gray-50">
                <KanbanBoard
                    columns={WORKFLOW_COLUMNS}
                    tasks={tasks}
                    onTaskMove={handleTaskMove}
                />
            </div>
        </div>
    );
};

export default PatientWorkflowTab;
