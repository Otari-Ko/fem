import { useEffect, useRef, useState } from 'react';
import { ChevronRight, FolderOpen, Folders, Plus } from 'lucide-react';
import { api, type ProjectLink } from './api';
import { useLanguage } from './language';

export default function ProjectsPanel({ active, disabled, open, browse, create }: {
  active?: string; disabled: boolean;
  open: (path: string) => void; browse: () => void; create: () => void;
}) {
  const { t, dateLocale } = useLanguage();
  const heading = useRef<HTMLHeadingElement>(null);
  const [projects, setProjects] = useState<ProjectLink[]>();
  const [error, setError] = useState('');
  useEffect(() => { heading.current?.focus(); }, []);
  useEffect(() => {
    let alive = true;
    void api<ProjectLink[]>('recent_projects').then((items) => {
      if (alive) { setProjects(items); setError(''); }
    }).catch((failure: unknown) => { if (alive) setError(String(failure)); });
    return () => { alive = false; };
  }, [dateLocale]);

  return <main className="projects-pane" aria-labelledby="projects-heading">
    <header className="pane-head"><div><Folders size={18} aria-hidden="true"/>
      <h2 id="projects-heading" ref={heading} tabIndex={-1}>{t('openProject')}</h2></div>
      <div className="head-actions">
        <button type="button" className="button" disabled={disabled} onClick={browse}><FolderOpen size={16} aria-hidden="true"/> {t('chooseProjectFolder')}</button>
        <button className="button primary" disabled={disabled} onClick={create}><Plus size={16}/> {t('newProject')}</button>
      </div>
    </header>
    <section className="projects-body" aria-labelledby="recent-projects-heading">
      <h3 id="recent-projects-heading">{t('recentProjects')}</h3>
      {error ? <p className="inline-error" role="alert">{error}</p>
        : !projects ? <p className="muted" role="status">{t('loadingProjects')}</p>
        : !projects.length ? <p className="muted">{t('noRecentProjects')}</p>
        : <ul className="project-list">{projects.map(({ path, name }) => <li key={path}>
          <button type="button" className="project-row" aria-current={path === active ? 'true' : undefined}
            title={path} disabled={disabled} onClick={() => open(path)}>
            <FolderOpen size={19} aria-hidden="true"/>
            <span className="project-row-copy"><strong>{name}</strong><small>{path}</small></span>
            {path === active && <small className="project-current">{t('currentProject')}</small>}
            <ChevronRight size={16} aria-hidden="true"/>
          </button>
        </li>)}</ul>}
    </section>
  </main>;
}
