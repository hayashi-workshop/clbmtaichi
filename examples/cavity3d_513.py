# cavity3d.py

import taichi as ti
import taichi.math as tm

from lb_solver.lbm_lib import lbm_skelton
from lb_utils.bc_kernel import BoundaryManager

from lb_utils.lbm_utils import save_vtk

ti.init(arch=ti.gpu, default_fp=ti.f32)

nd = (513, 513, 513)
u, Re = 0.1, 10000.0
nu = u*nd[0]/Re; omega = 1/(3*nu + 0.5)

from lb_solver.d3q27_Cumulant_kernel import ModelConfig # <- import 3D collision kernel -|
lbm = lbm_skelton(nd, config := ModelConfig(), omega)

bc_manager = BoundaryManager(nd, [2, 2, 2, 2, 2, 2], [ [0,0,0], [0,0,0], [0,0,0], [u,0,0], [0,0,0], [0,0,0] ])

# from lb_utils/render.py
@ti.kernel
def render_velocity(img_buffer: ti.template(), lbm: ti.template(), ijk_slice: ti.i32, vmax: ti.f32):
    skip1 = lbm.nx
    skip2 = lbm.nx + lbm.nz
    for i, k in ti.ndrange( ti.static((0, lbm.nx)), ti.static((0, lbm.nz)) ):
        Ibuf = ti.Vector((i, k))
        Imap = ti.Vector((i, k, ijk_slice))
        img_buffer[Ibuf] = apply_colormap_velocity( lbm.vel[Imap].norm(), vmax )

        Ibuf = ti.Vector((i+skip1, k))
        Imap = ti.Vector((ijk_slice, k, i))
        img_buffer[Ibuf] = apply_colormap_velocity( lbm.vel[Imap].norm(), vmax )

        Ibuf = ti.Vector((i+skip2, k))
        Imap = ti.Vector((i, ijk_slice, k)) 
        img_buffer[Ibuf] = apply_colormap_velocity( lbm.vel[Imap].norm(), vmax )


@ti.func
def apply_colormap_velocity(v, vmax):
    t_v = (v) / (vmax) # t_v = (v - self.vmin) / (self.vmax - self.vmin)
    t_v = tm.clamp(t_v, 0.0, 1.0)
    # plasma (dark purple->purple->red-orange->yellow)
    color = tm.vec3(0.0)
    if t_v < 0.33:
        color = tm.mix(tm.vec3(0.05, 0.02, 0.53), tm.vec3(0.49, 0.01, 0.56), t_v * 3)
    elif t_v < 0.66:
        color = tm.mix(tm.vec3(0.49, 0.01, 0.56), tm.vec3(0.88, 0.26, 0.2), (t_v - 0.33) * 3)
    else:
        color = tm.mix(tm.vec3(0.88, 0.26, 0.2), tm.vec3(0.94, 0.9, 0.13), (t_v - 0.66) * 3)

    return color

img_buffer = ti.Vector.field(3, dtype=ti.f32, shape=(nd[0]*3, nd[1])) # set (w, h) pix window

step, step_end = 0, 500000 # |--- run your simulation ---> #
while step < step_end:#renderer.window.running and step < step_end:
    f_pre, f_post = lbm.swap(step) # ! pseudo swap ! # this is much faster than value copy
    config.col_stream_core(lbm, f_pre, f_post)
    bc_manager.apply_bc(lbm, config, f_pre, f_post)
    step += 1

    if step % 500 == 0:
        print(f"current step {step}")

        render_velocity(img_buffer, lbm, ijk_slice=(nd[0]-1)//2, vmax=u*0.5)
        ti.tools.imwrite(img_buffer.to_numpy(), f"output/cavity3d_cube-{step:07d}.png")

save_vtk(lbm, step, f"output/cavity3d_513")
