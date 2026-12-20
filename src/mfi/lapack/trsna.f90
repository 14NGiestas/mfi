module mfi_lapack_trsna
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TRSNA.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trsna:strsna]], [[f77_trsna:dtrsna]], [[f77_trsna:ctrsna]], [[f77_trsna:ztrsna]].
interface mfi_trsna
    module procedure :: mfi_strsna
    module procedure :: mfi_dtrsna
    module procedure :: mfi_ctrsna
    module procedure :: mfi_ztrsna
end interface

contains

!> Modern interface for [[f77_trsna:f77_trsna]].
!> See also: [[mfi_trsna]], [[f77_trsna]].
!> Estimates reciprocal condition numbers of the eigenvalues (`s`) and/or
!> right eigenvectors (`sep`) of an upper triangular/quasi-triangular
!> matrix `t` (a Schur form), one value per eigenpair (at least `n`).
!>
!> `job` selects what is computed: `'E'` eigenvalues, `'V'` right
!> eigenvectors, `'B'` both. It defaults to `'B'` when `vl` and `vr` are
!> present, `'V'` otherwise. For `'E'`/`'B'` the eigenvectors must be
!> supplied in `vl`/`vr` (`n x n`, as returned by `mfi_trevc`); they are
!> not modified.
!>
!> `select` (at least `n` logicals), when present, restricts the estimates
!> to the selected eigenpairs (for a conjugate pair either column selects
!> both). `m` receives the number of values computed (0 on a wrapper
!> error).
!>
!> `s`/`sep` are zero-filled for the entries the selected `job` does not
!> compute; on a wrapper error they may be left untouched.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument; for example `'E'`/`'B'` without `vl`/`vr`).
pure subroutine mfi_strsna(t, s, sep, job, vl, vr, select, m, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: t(:,:)
    real(REAL32), intent(out) :: s(:)
    real(REAL32), intent(out) :: sep(:)
    character, intent(in), optional :: job
    character :: local_job
    real(REAL32), intent(in), optional :: vl(:,:), vr(:,:)
    logical,     intent(in), optional :: select(:)
    integer, intent(out), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    character :: howmny
    integer :: n, ldt, ldvl, ldvr, mm, ldwork, allocation_status, deallocation_status
    logical :: l_sel(1), need_vectors
    real(REAL32), allocatable :: local_vl(:,:), local_vr(:,:)
    real(REAL32), pointer :: work(:,:)
    real(REAL32), pointer :: local_s(:), local_sep(:)
    integer, pointer :: iwork(:)
    local_s => null()
    local_sep => null()
    work => null()
    iwork => null()
    l_sel(1) = .true.
    local_m = 0
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n .or. size(s) < n .or. size(sep) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(select)) then
        if (size(select) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(job)) then
        local_job = job
    else if (present(vl) .and. present(vr)) then
        local_job = 'B'
    else
        local_job = 'V'
    end if
    need_vectors = index('EeBb', local_job) > 0
    if (need_vectors .and. .not. (present(vl) .and. present(vr))) then
        local_info = -1001
        goto 404
    end if
    ldvl = max(1,n)
    ldvr = max(1,n)
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    ! copied because a pointer to an intent(in) dummy is not allowed in a pure procedure
    allocate(local_vl(ldvl,ldvl), local_vr(ldvr,ldvr), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_vl = 0.0_wp
    local_vr = 0.0_wp
    ! slices: whole-array assignment would reshape the local to vl's extent
    if (present(vl)) local_vl(1:n,1:n) = vl(1:n,1:n)
    if (present(vr)) local_vr(1:n,1:n) = vr(1:n,1:n)
    if (present(select)) then
        howmny = 'S'
    else
        howmny = 'A'
    end if
    mm = n
    ldwork = max(1,n)
    allocate(local_s(max(1,n)), local_sep(max(1,n)), work(ldwork, max(1,n+6)), &
             stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,2*(n-1))), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_s = 0.0_wp
    local_sep = 0.0_wp
    if (present(select)) then
        call f77_trsna(local_job, howmny, select, n, t, ldt, local_vl, ldvl, local_vr, ldvr, &
                          local_s, local_sep, mm, local_m, work, ldwork, iwork, local_info)
    else
        call f77_trsna(local_job, howmny, l_sel, n, t, ldt, local_vl, ldvl, local_vr, ldvr, &
                          local_s, local_sep, mm, local_m, work, ldwork, iwork, local_info)
    end if

    ! Error handling
 404 continue
    if (associated(local_s)) s(1:n) = local_s(1:n)
    if (associated(local_sep)) sep(1:n) = local_sep(1:n)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(local_s)) deallocate(local_s, stat=deallocation_status)
    if (associated(local_sep)) deallocate(local_sep, stat=deallocation_status)
    if (allocated(local_vl)) deallocate(local_vl, stat=deallocation_status)
    if (allocated(local_vr)) deallocate(local_vr, stat=deallocation_status)
    if (present(m)) m = local_m
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trsna', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trsna:f77_trsna]].
!> See also: [[mfi_trsna]], [[f77_trsna]].
!> Estimates reciprocal condition numbers of the eigenvalues (`s`) and/or
!> right eigenvectors (`sep`) of an upper triangular/quasi-triangular
!> matrix `t` (a Schur form), one value per eigenpair (at least `n`).
!>
!> `job` selects what is computed: `'E'` eigenvalues, `'V'` right
!> eigenvectors, `'B'` both. It defaults to `'B'` when `vl` and `vr` are
!> present, `'V'` otherwise. For `'E'`/`'B'` the eigenvectors must be
!> supplied in `vl`/`vr` (`n x n`, as returned by `mfi_trevc`); they are
!> not modified.
!>
!> `select` (at least `n` logicals), when present, restricts the estimates
!> to the selected eigenpairs (for a conjugate pair either column selects
!> both). `m` receives the number of values computed (0 on a wrapper
!> error).
!>
!> `s`/`sep` are zero-filled for the entries the selected `job` does not
!> compute; on a wrapper error they may be left untouched.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument; for example `'E'`/`'B'` without `vl`/`vr`).
pure subroutine mfi_dtrsna(t, s, sep, job, vl, vr, select, m, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: t(:,:)
    real(REAL64), intent(out) :: s(:)
    real(REAL64), intent(out) :: sep(:)
    character, intent(in), optional :: job
    character :: local_job
    real(REAL64), intent(in), optional :: vl(:,:), vr(:,:)
    logical,     intent(in), optional :: select(:)
    integer, intent(out), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    character :: howmny
    integer :: n, ldt, ldvl, ldvr, mm, ldwork, allocation_status, deallocation_status
    logical :: l_sel(1), need_vectors
    real(REAL64), allocatable :: local_vl(:,:), local_vr(:,:)
    real(REAL64), pointer :: work(:,:)
    real(REAL64), pointer :: local_s(:), local_sep(:)
    integer, pointer :: iwork(:)
    local_s => null()
    local_sep => null()
    work => null()
    iwork => null()
    l_sel(1) = .true.
    local_m = 0
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n .or. size(s) < n .or. size(sep) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(select)) then
        if (size(select) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(job)) then
        local_job = job
    else if (present(vl) .and. present(vr)) then
        local_job = 'B'
    else
        local_job = 'V'
    end if
    need_vectors = index('EeBb', local_job) > 0
    if (need_vectors .and. .not. (present(vl) .and. present(vr))) then
        local_info = -1001
        goto 404
    end if
    ldvl = max(1,n)
    ldvr = max(1,n)
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    ! copied because a pointer to an intent(in) dummy is not allowed in a pure procedure
    allocate(local_vl(ldvl,ldvl), local_vr(ldvr,ldvr), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_vl = 0.0_wp
    local_vr = 0.0_wp
    ! slices: whole-array assignment would reshape the local to vl's extent
    if (present(vl)) local_vl(1:n,1:n) = vl(1:n,1:n)
    if (present(vr)) local_vr(1:n,1:n) = vr(1:n,1:n)
    if (present(select)) then
        howmny = 'S'
    else
        howmny = 'A'
    end if
    mm = n
    ldwork = max(1,n)
    allocate(local_s(max(1,n)), local_sep(max(1,n)), work(ldwork, max(1,n+6)), &
             stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,2*(n-1))), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_s = 0.0_wp
    local_sep = 0.0_wp
    if (present(select)) then
        call f77_trsna(local_job, howmny, select, n, t, ldt, local_vl, ldvl, local_vr, ldvr, &
                          local_s, local_sep, mm, local_m, work, ldwork, iwork, local_info)
    else
        call f77_trsna(local_job, howmny, l_sel, n, t, ldt, local_vl, ldvl, local_vr, ldvr, &
                          local_s, local_sep, mm, local_m, work, ldwork, iwork, local_info)
    end if

    ! Error handling
 404 continue
    if (associated(local_s)) s(1:n) = local_s(1:n)
    if (associated(local_sep)) sep(1:n) = local_sep(1:n)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(local_s)) deallocate(local_s, stat=deallocation_status)
    if (associated(local_sep)) deallocate(local_sep, stat=deallocation_status)
    if (allocated(local_vl)) deallocate(local_vl, stat=deallocation_status)
    if (allocated(local_vr)) deallocate(local_vr, stat=deallocation_status)
    if (present(m)) m = local_m
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trsna', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trsna:f77_trsna]].
!> See also: [[mfi_trsna]], [[f77_trsna]].
!> Estimates reciprocal condition numbers of the eigenvalues (`s`) and/or
!> right eigenvectors (`sep`) of an upper triangular/quasi-triangular
!> matrix `t` (a Schur form), one value per eigenpair (at least `n`).
!>
!> `job` selects what is computed: `'E'` eigenvalues, `'V'` right
!> eigenvectors, `'B'` both. It defaults to `'B'` when `vl` and `vr` are
!> present, `'V'` otherwise. For `'E'`/`'B'` the eigenvectors must be
!> supplied in `vl`/`vr` (`n x n`, as returned by `mfi_trevc`); they are
!> not modified.
!>
!> `select` (at least `n` logicals), when present, restricts the estimates
!> to the selected eigenpairs (for a conjugate pair either column selects
!> both). `m` receives the number of values computed (0 on a wrapper
!> error).
!>
!> `s`/`sep` are zero-filled for the entries the selected `job` does not
!> compute; on a wrapper error they may be left untouched.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument; for example `'E'`/`'B'` without `vl`/`vr`).
pure subroutine mfi_ctrsna(t, s, sep, job, vl, vr, select, m, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: t(:,:)
    real(REAL32), intent(out) :: s(:)
    real(REAL32), intent(out) :: sep(:)
    character, intent(in), optional :: job
    character :: local_job
    complex(REAL32), intent(in), optional :: vl(:,:), vr(:,:)
    logical,     intent(in), optional :: select(:)
    integer, intent(out), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    character :: howmny
    integer :: n, ldt, ldvl, ldvr, mm, ldwork, allocation_status, deallocation_status
    logical :: l_sel(1), need_vectors
    complex(REAL32), allocatable :: local_vl(:,:), local_vr(:,:)
    complex(REAL32), pointer :: work(:,:)
    real(REAL32), pointer :: local_s(:), local_sep(:)
    real(REAL32), pointer :: rwork(:)
    local_s => null()
    local_sep => null()
    work => null()
    rwork => null()
    l_sel(1) = .true.
    local_m = 0
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n .or. size(s) < n .or. size(sep) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(select)) then
        if (size(select) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(job)) then
        local_job = job
    else if (present(vl) .and. present(vr)) then
        local_job = 'B'
    else
        local_job = 'V'
    end if
    need_vectors = index('EeBb', local_job) > 0
    if (need_vectors .and. .not. (present(vl) .and. present(vr))) then
        local_info = -1001
        goto 404
    end if
    ldvl = max(1,n)
    ldvr = max(1,n)
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    ! copied because a pointer to an intent(in) dummy is not allowed in a pure procedure
    allocate(local_vl(ldvl,ldvl), local_vr(ldvr,ldvr), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_vl = 0.0_wp
    local_vr = 0.0_wp
    ! slices: whole-array assignment would reshape the local to vl's extent
    if (present(vl)) local_vl(1:n,1:n) = vl(1:n,1:n)
    if (present(vr)) local_vr(1:n,1:n) = vr(1:n,1:n)
    if (present(select)) then
        howmny = 'S'
    else
        howmny = 'A'
    end if
    mm = n
    ldwork = max(1,n)
    allocate(local_s(max(1,n)), local_sep(max(1,n)), work(ldwork, max(1,n+6)), &
             stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_s = 0.0_wp
    local_sep = 0.0_wp
    if (present(select)) then
        call f77_trsna(local_job, howmny, select, n, t, ldt, local_vl, ldvl, local_vr, ldvr, &
                          local_s, local_sep, mm, local_m, work, ldwork, rwork, local_info)
    else
        call f77_trsna(local_job, howmny, l_sel, n, t, ldt, local_vl, ldvl, local_vr, ldvr, &
                          local_s, local_sep, mm, local_m, work, ldwork, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (associated(local_s)) s(1:n) = local_s(1:n)
    if (associated(local_sep)) sep(1:n) = local_sep(1:n)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(local_s)) deallocate(local_s, stat=deallocation_status)
    if (associated(local_sep)) deallocate(local_sep, stat=deallocation_status)
    if (allocated(local_vl)) deallocate(local_vl, stat=deallocation_status)
    if (allocated(local_vr)) deallocate(local_vr, stat=deallocation_status)
    if (present(m)) m = local_m
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trsna', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trsna:f77_trsna]].
!> See also: [[mfi_trsna]], [[f77_trsna]].
!> Estimates reciprocal condition numbers of the eigenvalues (`s`) and/or
!> right eigenvectors (`sep`) of an upper triangular/quasi-triangular
!> matrix `t` (a Schur form), one value per eigenpair (at least `n`).
!>
!> `job` selects what is computed: `'E'` eigenvalues, `'V'` right
!> eigenvectors, `'B'` both. It defaults to `'B'` when `vl` and `vr` are
!> present, `'V'` otherwise. For `'E'`/`'B'` the eigenvectors must be
!> supplied in `vl`/`vr` (`n x n`, as returned by `mfi_trevc`); they are
!> not modified.
!>
!> `select` (at least `n` logicals), when present, restricts the estimates
!> to the selected eigenpairs (for a conjugate pair either column selects
!> both). `m` receives the number of values computed (0 on a wrapper
!> error).
!>
!> `s`/`sep` are zero-filled for the entries the selected `job` does not
!> compute; on a wrapper error they may be left untouched.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument; for example `'E'`/`'B'` without `vl`/`vr`).
pure subroutine mfi_ztrsna(t, s, sep, job, vl, vr, select, m, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: t(:,:)
    real(REAL64), intent(out) :: s(:)
    real(REAL64), intent(out) :: sep(:)
    character, intent(in), optional :: job
    character :: local_job
    complex(REAL64), intent(in), optional :: vl(:,:), vr(:,:)
    logical,     intent(in), optional :: select(:)
    integer, intent(out), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    character :: howmny
    integer :: n, ldt, ldvl, ldvr, mm, ldwork, allocation_status, deallocation_status
    logical :: l_sel(1), need_vectors
    complex(REAL64), allocatable :: local_vl(:,:), local_vr(:,:)
    complex(REAL64), pointer :: work(:,:)
    real(REAL64), pointer :: local_s(:), local_sep(:)
    real(REAL64), pointer :: rwork(:)
    local_s => null()
    local_sep => null()
    work => null()
    rwork => null()
    l_sel(1) = .true.
    local_m = 0
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n .or. size(s) < n .or. size(sep) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(select)) then
        if (size(select) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(job)) then
        local_job = job
    else if (present(vl) .and. present(vr)) then
        local_job = 'B'
    else
        local_job = 'V'
    end if
    need_vectors = index('EeBb', local_job) > 0
    if (need_vectors .and. .not. (present(vl) .and. present(vr))) then
        local_info = -1001
        goto 404
    end if
    ldvl = max(1,n)
    ldvr = max(1,n)
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    ! copied because a pointer to an intent(in) dummy is not allowed in a pure procedure
    allocate(local_vl(ldvl,ldvl), local_vr(ldvr,ldvr), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_vl = 0.0_wp
    local_vr = 0.0_wp
    ! slices: whole-array assignment would reshape the local to vl's extent
    if (present(vl)) local_vl(1:n,1:n) = vl(1:n,1:n)
    if (present(vr)) local_vr(1:n,1:n) = vr(1:n,1:n)
    if (present(select)) then
        howmny = 'S'
    else
        howmny = 'A'
    end if
    mm = n
    ldwork = max(1,n)
    allocate(local_s(max(1,n)), local_sep(max(1,n)), work(ldwork, max(1,n+6)), &
             stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_s = 0.0_wp
    local_sep = 0.0_wp
    if (present(select)) then
        call f77_trsna(local_job, howmny, select, n, t, ldt, local_vl, ldvl, local_vr, ldvr, &
                          local_s, local_sep, mm, local_m, work, ldwork, rwork, local_info)
    else
        call f77_trsna(local_job, howmny, l_sel, n, t, ldt, local_vl, ldvl, local_vr, ldvr, &
                          local_s, local_sep, mm, local_m, work, ldwork, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (associated(local_s)) s(1:n) = local_s(1:n)
    if (associated(local_sep)) sep(1:n) = local_sep(1:n)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(local_s)) deallocate(local_s, stat=deallocation_status)
    if (associated(local_sep)) deallocate(local_sep, stat=deallocation_status)
    if (allocated(local_vl)) deallocate(local_vl, stat=deallocation_status)
    if (allocated(local_vr)) deallocate(local_vr, stat=deallocation_status)
    if (present(m)) m = local_m
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trsna', local_info)
    end if
end subroutine
end module

