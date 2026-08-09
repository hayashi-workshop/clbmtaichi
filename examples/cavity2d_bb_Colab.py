# cavity2d_bb_Colab.py

import taichi as ti
import taichi.math as tm

from lb_solver.lbm_lib import lbm_skelton
from lb_utils.bback_kernel import BounceBackManager

ti.init(arch=ti.gpu, default_fp=ti.f32)

nd = (801, 401)
u, Re = 0.1, 10000000.0
nu = u*nd[0]/Re; omega = 1/(3*nu + 0.5)

from lb_solver.d2q9_Cumulant_kernel import ModelConfig
lbm = lbm_skelton(nd, config := ModelConfig(mode="push"), omega)

bc_manager = BounceBackManager(nd, [2, 2, 2, 2], [ [0, 0], [0,0], [0,0], [u,0] ])

# from lb_utils/render.py
@ti.kernel
def render_vorticity(img_buffer: ti.template(), lbm: ti.template(), vmin: ti.f32, vmax: ti.f32):
    for i, j in ti.ndrange((1, lbm.nx - 1), (1, lbm.ny - 1)):
        vorticity = (lbm.vel[i+1, j].y - lbm.vel[i-1, j].y) - \
                    (lbm.vel[i, j+1].x - lbm.vel[i, j-1].x)
        img_buffer[i, j] = apply_colormap_vorticity( vorticity, vmin, vmax )

@ti.func
def apply_colormap_vorticity(v, vmin, vmax):
    t_v = (v - vmin) / (vmax - vmin)
    t_v = tm.clamp(t_v, 0.0, 1.0)
    # (yellow->orange->black->green->cyan)
    color = tm.vec3(0.0)
    if t_v < 0.25: # yellow (1,1,0) -> orange (0.95, 0.49, 0.02)
        color = tm.mix(tm.vec3(1.0, 1.0, 0.0), tm.vec3(0.953, 0.490, 0.016), t_v * 4)
    elif t_v < 0.5: # orange -> black (0,0,0)
        color = tm.mix(tm.vec3(0.953, 0.490, 0.016), tm.vec3(0.0, 0.0, 0.0), (t_v - 0.25) * 4)
    elif t_v < 0.75: # black -> green (0.18, 0.98, 0.53)
        color = tm.mix(tm.vec3(0.0, 0.0, 0.0), tm.vec3(0.176, 0.976, 0.529), (t_v - 0.5) * 4)
    else: # green -> cyan (0,1,1)
        color = tm.mix(tm.vec3(0.176, 0.976, 0.529), tm.vec3(0.0, 1.0, 1.0), (t_v - 0.75) * 4)            

    return color

img_buffer = ti.Vector.field(3, dtype=ti.f32, shape=(nd[0], nd[1])) # set (w, h) pix window

step, step_end = 0, 1000000 # |--- run your simulation ---> #
while step < step_end:
    for _ in range(500):
        f_pre, f_post = lbm.swap(step) # ! pseudo swap ! # this is much faster than value copy
        config.col_stream_core(lbm, f_pre, f_post)
        bc_manager.apply_bc(lbm, config, f_pre, f_post)
        step += 1

        if step % 10000 == 0:
            print(f"current step {step}")
    
    render_vorticity(img_buffer, lbm, vmin=-u*0.1, vmax=u*0.1)
    ti.tools.imwrite(img_buffer.to_numpy(), f"output/cavity2d_bb-{step}.png")
