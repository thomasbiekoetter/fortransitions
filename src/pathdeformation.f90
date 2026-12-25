module fortransitions__pathdeformation
!! Port of pathDeformation.fullTunneling: find the instanton solution in
!! multiple field dimensions by looping over
!!   1. fitting a spline to the path,
!!   2. solving the one-dimensional tunneling problem along the path,
!!   3. deforming the path to satisfy the transverse equations of motion,
!!   4. checking for convergence.

  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

  use fortransitions__config, only : wp
  use fortransitions__config, only : status_ok
  use fortransitions__config, only : err_deformation
  use fortransitions__config, only : err_spline
  use fortransitions__config, only : err_numerical
  use fortransitions__potentials, only : potential_nd
  use fortransitions__tunneling1d, only : single_field_instanton
  use fortransitions__tunneling1d, only : profile1d
  use fortransitions__splinepath, only : spline_path
  use fortransitions__deformation, only : deformation_spline

  implicit none

  private

  public :: full_tunneling_result
  public :: full_tunneling

  type :: full_tunneling_result
    !! The namedtuple "fullTunneling_rval" of the Python package.
    type(profile1d) :: profile
      !! The one-dimensional bubble profile along the path. `profile%phi`
      !! is the distance along the path, in one-to-one correspondence with
      !! the rows of `phi`.
    real(wp), allocatable :: phi(:, :)
      !! Points along the final deformed path, shape (npoints, ndim).
    real(wp) :: action = 0.0_wp
      !! Euclidean action of the instanton.
    real(wp) :: action_pot = 0.0_wp
      !! Action estimated from the potential term of the integrand alone,
      !! rescaled by Derrick's theorem (2/(2-d) * S_pot with d = alpha+1).
      !! Equals `action` for an exact solution of the bounce equation;
      !! the difference is a diagnostic of the solution quality.
    real(wp) :: action_kin = 0.0_wp
      !! Action estimated from the kinetic term of the integrand alone,
      !! rescaled by Derrick's theorem (2/d * S_kin with d = alpha+1).
      !! Equals `action` for an exact solution of the bounce equation.
    real(wp) :: fratio = 0.0_wp
      !! Largest transverse force on the final path relative to the
      !! largest potential gradient (zero for a perfect solution).
    integer :: num_iters = 0
      !! Number of tunneling/deformation iterations performed.
    logical :: converged = .false.
      !! True if the deformation converged before maxiter was reached.
  end type full_tunneling_result

contains

  subroutine full_tunneling(path_pts, pot, res, status, maxiter, verbose,  &
      v_spline_samples, alpha, npoints, nb, kb, fix_start, fix_end,  &
      deform_verbose, xtol, phitol, v_mode, fratio_conv)
    !! Calculate the instanton solution in multiple field dimensions.
    !! Port of pathDeformation.fullTunneling (with the default
    !! tunneling_class = SingleFieldInstanton and
    !! deformation_class = Deformation_Spline).

    real(wp), intent(in) :: path_pts(:, :)
      !! Initial guess for the tunneling path, shape (num_points, ndim).
      !! The first point should be at (or near) the stable minimum (the
      !! minimum to which the field tunnels), and the last point at the
      !! metastable minimum.
    class(potential_nd), intent(inout), target :: pot
      !! The potential V and its gradient.
    type(full_tunneling_result), intent(out) :: res
    integer, intent(out) :: status
    integer, intent(in), optional :: maxiter
      !! Maximum number of allowed deformation/tunneling iterations
      !! (default 20).
    logical, intent(in), optional :: verbose
      !! If true, print a message at the start of each iteration
      !! (default false).
    integer, intent(in), optional :: v_spline_samples
      !! Number of potential samples for the path spline (default 100;
      !! must be positive). Ignored if v_mode = "direct".
    real(wp), intent(in), optional :: alpha
      !! Friction coefficient for the 1d tunneling (default 2).
    integer, intent(in), optional :: npoints
      !! Number of points in the 1d profile (default 500).
    integer, intent(in), optional :: nb
      !! Number of deformation basis splines (default 10).
    integer, intent(in), optional :: kb
      !! Order of the deformation basis splines (default 3).
    logical, intent(in), optional :: fix_start
    logical, intent(in), optional :: fix_end
      !! Hold the first/last path point fixed during deformation
      !! (default false).
    logical, intent(in), optional :: deform_verbose
      !! Verbosity of the deformation loop. Defaults to the value of
      !! `verbose`, so passing only `verbose` controls all output. (The
      !! Python code always prints the deformation messages.)
    real(wp), intent(in), optional :: xtol
      !! Target accuracy of the release-point bisection in the 1d
      !! tunneling (default 1e-4, like Python). With the default, the
      !! action typically carries a relative error at the few-1e-3
      !! level, visible as the spread between `res%action`,
      !! `res%action_pot` and `res%action_kin`. Tightening xtol and
      !! phitol (e.g. to 1e-9) removes it at little extra cost.
    real(wp), intent(in), optional :: phitol
      !! Fractional error tolerance of the profile integration in the 1d
      !! tunneling (default 1e-4, like Python). See `xtol`.
    character(len=*), intent(in), optional :: v_mode
      !! How the potential along the path is obtained (see spline_path):
      !! "spline" (default, like Python) interpolates v_spline_samples
      !! samples of V; "direct" (V_spline_samples=None in Python)
      !! evaluates V and its gradient directly along the path. Use
      !! "direct" if the barrier is narrow compared to the path length,
      !! e.g. very close to the metastable minimum, where 100 samples do
      !! not resolve it.
    real(wp), intent(in), optional :: fratio_conv
      !! Convergence criterion of the path deformation (default 0.02, like
      !! Python; must be positive): the deformation stops when the ratio
      !! of the maximum normal force to the maximum potential gradient is
      !! below it (on the first step, below 5*fratio_conv). Smaller values
      !! (e.g. 0.005) reduce the small jumps of the action when the
      !! parameters of the potential are varied. If the path cannot be
      !! resolved to this accuracy with nb basis splines, all maxiter
      !! iterations are used and `res%converged` is false, although the
      !! action can be accurate.

    integer :: maxiter_
    logical :: verbose_
    logical :: deform_verbose_
    type(spline_path), target :: path
    type(single_field_instanton) :: tobj
    type(deformation_spline) :: deform_obj
    type(profile1d) :: prof
    real(wp), allocatable :: pts(:, :)
    real(wp), allocatable :: phi(:)
    real(wp), allocatable :: dphi(:)
    real(wp), allocatable :: f(:, :)
    real(wp), allocatable :: dv(:, :)
    real(wp) :: f_max
    real(wp) :: dv_max
    integer :: num_iter
    integer :: i
    logical :: converged
    integer :: st

    maxiter_ = 20
    verbose_ = .false.
    if (present(maxiter)) maxiter_ = maxiter
    if (present(verbose)) verbose_ = verbose
    deform_verbose_ = verbose_
    if (present(deform_verbose)) deform_verbose_ = deform_verbose
    if (maxiter_ <= 0) then
      error stop "full_tunneling: maxiter must be positive"
    end if
    if (present(fratio_conv)) then
      if (fratio_conv <= 0.0_wp) then
        error stop "full_tunneling: fratio_conv must be positive"
      end if
    end if

    status = status_ok
    res%converged = .false.
    pts = path_pts

    do num_iter = 1, maxiter_
      res%num_iters = num_iter
      if (verbose_) print "(a,i0)", "Starting tunneling step ", num_iter
      ! 1. Fit the spline to the path.
      call path%init(pts, pot, st, v_spline_samples=v_spline_samples,  &
        v_mode=v_mode, extend_to_minima=.true., reeval_distances=.true.)
      if (path%eval_iflag /= 0) then
        status = err_spline
        return
      end if
      if (st /= status_ok) then
        status = st
        return
      end if
      ! 2. Do 1d tunneling along the path.
      call tobj%init(0.0_wp, path%length, path, st, alpha=alpha)
      if (path%eval_iflag /= 0) then
        status = err_spline
        return
      end if
      if (st /= status_ok) then
        status = st
        return
      end if
      call tobj%find_profile(prof, st, npoints=npoints, xtol=xtol,  &
        phitol=phitol)
      ! A broken spline evaluation (e.g. extreme extrapolation, bspline
      ! iflag 407) usually also derails the integration, so report it
      ! with priority over the profile status.
      if (path%eval_iflag /= 0) then
        status = err_spline
        return
      end if
      if (st /= status_ok) then
        status = st
        return
      end if
      call tobj%evenly_spaced_phi(prof%phi, prof%dphi, size(prof%phi),  &
        .false., phi, dphi)
      dphi(1) = 0.0_wp
      dphi(size(dphi)) = 0.0_wp  ! enforce this
      ! 3. Deform the path.
      pts = path%pts_many(phi)  ! multi-dimensional points
      if (path%eval_iflag /= 0) then
        status = err_spline
        return
      end if
      call deform_obj%init(pts, dphi, pot, st, nb=nb, kb=kb,  &
        fix_start=fix_start, fix_end=fix_end)
      if (st /= status_ok) then
        status = st
        return
      end if
      call deform_obj%deform_path(converged, st,  &
        fratio_conv=fratio_conv, verbose=deform_verbose_)
      if (st == err_deformation) then
        ! Mirrors the Python code, which catches DeformationError, prints
        ! it and continues with converged = False.
        converged = .false.
      else if (st /= status_ok) then
        status = st
        return
      end if
      pts = deform_obj%phi
      if (.not. all(ieee_is_finite(pts))) then
        ! Not in Python: a non-finite gradient of the potential gives a
        ! non-finite path, on which the next iteration would not terminate
        ! in reasonable time.
        status = err_numerical
        return
      end if
      ! 4. Check convergence. If the deformation converged after one step,
      ! then assume that the path is a good solution.
      if (converged .and. deform_obj%num_steps < 2) then
        res%converged = .true.
        exit
      end if
    end do
    if (.not. res%converged .and. verbose_) then
      print "(a)", "Reached maxiter in full_tunneling. No convergence."
    end if

    ! Calculate the ratio of the maximum perpendicular force to the
    ! maximum gradient. Make sure to go back a step and use the forces on
    ! the path, not the most recently deformed path.
    call deform_obj%init(pts, dphi, pot, st, nb=nb, kb=kb,  &
      fix_start=fix_start, fix_end=fix_end)
    if (st /= status_ok) then
      status = st
      return
    end if
    call deform_obj%forces(f, dv)
    f_max = 0.0_wp
    dv_max = 0.0_wp
    do i = 1, size(f, 1)
      f_max = max(f_max, norm2(f(i, :)))
      dv_max = max(dv_max, norm2(dv(i, :)))
    end do
    res%fratio = f_max/dv_max

    ! Assemble the output.
    res%profile = prof
    res%phi = path%pts_many(prof%phi)
    res%action = tobj%find_action(prof, action_pot=res%action_pot,  &
      action_kin=res%action_kin)
    if (path%eval_iflag /= 0) then
      status = err_spline
      return
    end if

  end subroutine full_tunneling

end module fortransitions__pathdeformation
