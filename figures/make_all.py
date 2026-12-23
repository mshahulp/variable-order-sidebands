"""Generate all manuscript figures as SVG into figures/svg/ (set VOSB_PNG=1 for PNG previews too). Usage: python make_all.py"""
import runpy, os
here = os.path.dirname(os.path.abspath(__file__))
for f in ('fig1_minimal_error', 'fig2_inversion', 'fig3_convergence', 'fig4_spectrum', 'fig5_control_errors'):
    print('==', f); runpy.run_path(os.path.join(here, f + '.py'), run_name='__main__')
