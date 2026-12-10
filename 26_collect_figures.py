"""Step 26: copy the rendered figures to figures_for_submission/ under the names used in the article."""
import shutil, os
# Main article: Figs. 1-10; Supplementary Material: Figs. S1-S3; extended material (not in the article): Extended_*.
MAP = {'fig1': 'Figure_1', 'fig6': 'Figure_2', 'fig_scale': 'Figure_3', 'fig7': 'Figure_4', 'fig_feasibility': 'Figure_5',
       'fig_flex': 'Figure_6', 'fig_dropout': 'Figure_7', 'fig_monthly_feasibility': 'Figure_8', 'fig_frontier': 'Figure_9',
       'fig_adequacy_consensus': 'Figure_10', 'fig_university': 'Figure_11', 'figGA': 'Graphical_abstract',
       'fig3': 'Figure_S1', 'fig4': 'Figure_S2', 'fig_robust': 'Figure_S3', 'fig_availability': 'Figure_S4',
       'fig2': 'Extended_1', 'fig5': 'Extended_2', 'fig8': 'Extended_3', 'figB1': 'Extended_4', 'fig10': 'Extended_5'}
if os.path.isdir('figures_for_submission'): shutil.rmtree('figures_for_submission')   # regenerated output folder; avoids stale numbering
os.makedirs('figures_for_submission', exist_ok=True)
for src, dst in MAP.items():
    for ext in ('png', 'pdf'):
        if os.path.exists(f'{src}.{ext}'): shutil.copy(f'{src}.{ext}', f'figures_for_submission/{dst}.{ext}')
print('figures collected:', sorted(os.listdir('figures_for_submission')))
