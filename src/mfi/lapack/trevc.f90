module mfi_lapack_trevc
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for TREVC.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trevc:strevc]], [[f77_trevc:dtrevc]], [[f77_trevc:ctrevc]], [[f77_trevc:ztrevc]].
interface mfi_trevc
    module procedure :: mfi_strevc
    module procedure :: mfi_dtrevc
    module procedure :: mfi_ctrevc
    module procedure :: mfi_ztrevc
end interface

contains

!> Modern interface for [[f77_trevc:f77_trevc]].
!> See also: [[mfi_trevc]], [[f77_trevc]].
!> Computes some or all eigenvectors of an upper triangular or
!> quasi-triangular matrix `t` (a Schur form, as returned by e.g.
!> `mfi_hseqr` or `mfi_hgeqz`).
!>
!> `vl`/`vr` (at least `n x n`) receive the left/right eigenvectors; at
!> least one must be present and `side` is derived from which ones are
!> (`'B'` when both). For real types the eigenvectors of a conjugate
!> pair are packed in two consecutive columns as in `mfi_geev`.
!>
!> `select` (at least `n` logicals), when present, restricts the
!> computation to the selected eigenvectors (`howmny` defaults to `'S'`),
!> otherwise all are computed (`'A'`). It is not modified: LAPACK may
!> standardize it for conjugate pairs, so the wrapper works on a copy.
!> With `howmny='B'` the eigenvectors are additionally back-transformed
!> using the Schur vectors supplied in `vl`/`vr` on entry. `m` receives
!> the number of columns computed (0 on a wrapper error).
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_strevc(t, vl, vr, select, side, howmny, m, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: t(:,:)
    real(REAL32), intent(inout), optional, target :: vl(:,:), vr(:,:)
    logical,     intent(in),    optional :: select(:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: howmny
    character :: local_howmny
    integer, intent(out), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldt, ldvl, ldvr, mm, allocation_status, deallocation_status
    real(REAL32), target :: l_vl2(1,1), l_vr2(1,1)
    real(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    logical, pointer :: local_select(:)
    local_vl => null()
    local_vr => null()
    local_select => null()
    work => null()
    local_m = 0
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(select)) then
        if (size(select) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        local_vl => l_vl2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        local_vr => l_vr2
        ldvr = 1
    end if
    if (present(side)) then
        local_side = side
    else if (present(vl) .and. present(vr)) then
        local_side = 'B'
    else if (present(vl)) then
        local_side = 'L'
    else if (present(vr)) then
        local_side = 'R'
    else
        local_info = -1001
        goto 404
    end if
    if ((index('LlBb', local_side) > 0 .and. .not. present(vl)) .or. &
        (index('RrBb', local_side) > 0 .and. .not. present(vr))) then
        local_info = -1001
        goto 404
    end if
    if (present(howmny)) then
        local_howmny = howmny
    else if (present(select)) then
        local_howmny = 'S'
    else
        local_howmny = 'A'
    end if
    if (index('Ss', local_howmny) > 0 .and. .not. present(select)) then
        local_info = -1001
        goto 404
    end if
    mm = n
    allocate(local_select(max(1,n)), work(max(1,3*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(select)) then
        local_select(1:n) = select(1:n)
    else
        local_select = .true.
    end if
    call f77_trevc(local_side, local_howmny, local_select, n, t, ldt, local_vl, ldvl, &
                      local_vr, ldvr, mm, local_m, work, local_info)

    ! Error handling
 404 continue
    if (associated(local_select)) deallocate(local_select, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(m)) m = local_m
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trevc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trevc:f77_trevc]].
!> See also: [[mfi_trevc]], [[f77_trevc]].
!> Computes some or all eigenvectors of an upper triangular or
!> quasi-triangular matrix `t` (a Schur form, as returned by e.g.
!> `mfi_hseqr` or `mfi_hgeqz`).
!>
!> `vl`/`vr` (at least `n x n`) receive the left/right eigenvectors; at
!> least one must be present and `side` is derived from which ones are
!> (`'B'` when both). For real types the eigenvectors of a conjugate
!> pair are packed in two consecutive columns as in `mfi_geev`.
!>
!> `select` (at least `n` logicals), when present, restricts the
!> computation to the selected eigenvectors (`howmny` defaults to `'S'`),
!> otherwise all are computed (`'A'`). It is not modified: LAPACK may
!> standardize it for conjugate pairs, so the wrapper works on a copy.
!> With `howmny='B'` the eigenvectors are additionally back-transformed
!> using the Schur vectors supplied in `vl`/`vr` on entry. `m` receives
!> the number of columns computed (0 on a wrapper error).
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dtrevc(t, vl, vr, select, side, howmny, m, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: t(:,:)
    real(REAL64), intent(inout), optional, target :: vl(:,:), vr(:,:)
    logical,     intent(in),    optional :: select(:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: howmny
    character :: local_howmny
    integer, intent(out), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldt, ldvl, ldvr, mm, allocation_status, deallocation_status
    real(REAL64), target :: l_vl2(1,1), l_vr2(1,1)
    real(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    logical, pointer :: local_select(:)
    local_vl => null()
    local_vr => null()
    local_select => null()
    work => null()
    local_m = 0
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(select)) then
        if (size(select) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        local_vl => l_vl2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        local_vr => l_vr2
        ldvr = 1
    end if
    if (present(side)) then
        local_side = side
    else if (present(vl) .and. present(vr)) then
        local_side = 'B'
    else if (present(vl)) then
        local_side = 'L'
    else if (present(vr)) then
        local_side = 'R'
    else
        local_info = -1001
        goto 404
    end if
    if ((index('LlBb', local_side) > 0 .and. .not. present(vl)) .or. &
        (index('RrBb', local_side) > 0 .and. .not. present(vr))) then
        local_info = -1001
        goto 404
    end if
    if (present(howmny)) then
        local_howmny = howmny
    else if (present(select)) then
        local_howmny = 'S'
    else
        local_howmny = 'A'
    end if
    if (index('Ss', local_howmny) > 0 .and. .not. present(select)) then
        local_info = -1001
        goto 404
    end if
    mm = n
    allocate(local_select(max(1,n)), work(max(1,3*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(select)) then
        local_select(1:n) = select(1:n)
    else
        local_select = .true.
    end if
    call f77_trevc(local_side, local_howmny, local_select, n, t, ldt, local_vl, ldvl, &
                      local_vr, ldvr, mm, local_m, work, local_info)

    ! Error handling
 404 continue
    if (associated(local_select)) deallocate(local_select, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(m)) m = local_m
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trevc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trevc:f77_trevc]].
!> See also: [[mfi_trevc]], [[f77_trevc]].
!> Computes some or all eigenvectors of an upper triangular or
!> quasi-triangular matrix `t` (a Schur form, as returned by e.g.
!> `mfi_hseqr` or `mfi_hgeqz`).
!>
!> `vl`/`vr` (at least `n x n`) receive the left/right eigenvectors; at
!> least one must be present and `side` is derived from which ones are
!> (`'B'` when both). For real types the eigenvectors of a conjugate
!> pair are packed in two consecutive columns as in `mfi_geev`.
!>
!> `select` (at least `n` logicals), when present, restricts the
!> computation to the selected eigenvectors (`howmny` defaults to `'S'`),
!> otherwise all are computed (`'A'`). It is not modified: LAPACK may
!> standardize it for conjugate pairs, so the wrapper works on a copy.
!> With `howmny='B'` the eigenvectors are additionally back-transformed
!> using the Schur vectors supplied in `vl`/`vr` on entry. `m` receives
!> the number of columns computed (0 on a wrapper error).
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_ctrevc(t, vl, vr, select, side, howmny, m, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: t(:,:)
    complex(REAL32), intent(inout), optional, target :: vl(:,:), vr(:,:)
    logical,     intent(in),    optional :: select(:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: howmny
    character :: local_howmny
    integer, intent(out), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldt, ldvl, ldvr, mm, allocation_status, deallocation_status
    complex(REAL32), target :: l_vl2(1,1), l_vr2(1,1)
    complex(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    logical, pointer :: local_select(:)
    real(REAL32), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    local_select => null()
    work => null()
    rwork => null()
    local_m = 0
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(select)) then
        if (size(select) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        local_vl => l_vl2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        local_vr => l_vr2
        ldvr = 1
    end if
    if (present(side)) then
        local_side = side
    else if (present(vl) .and. present(vr)) then
        local_side = 'B'
    else if (present(vl)) then
        local_side = 'L'
    else if (present(vr)) then
        local_side = 'R'
    else
        local_info = -1001
        goto 404
    end if
    if ((index('LlBb', local_side) > 0 .and. .not. present(vl)) .or. &
        (index('RrBb', local_side) > 0 .and. .not. present(vr))) then
        local_info = -1001
        goto 404
    end if
    if (present(howmny)) then
        local_howmny = howmny
    else if (present(select)) then
        local_howmny = 'S'
    else
        local_howmny = 'A'
    end if
    if (index('Ss', local_howmny) > 0 .and. .not. present(select)) then
        local_info = -1001
        goto 404
    end if
    mm = n
    allocate(local_select(max(1,n)), work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(select)) then
        local_select(1:n) = select(1:n)
    else
        local_select = .true.
    end if
    call f77_trevc(local_side, local_howmny, local_select, n, t, ldt, local_vl, ldvl, &
                      local_vr, ldvr, mm, local_m, work, rwork, local_info)

    ! Error handling
 404 continue
    if (associated(local_select)) deallocate(local_select, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(m)) m = local_m
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trevc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trevc:f77_trevc]].
!> See also: [[mfi_trevc]], [[f77_trevc]].
!> Computes some or all eigenvectors of an upper triangular or
!> quasi-triangular matrix `t` (a Schur form, as returned by e.g.
!> `mfi_hseqr` or `mfi_hgeqz`).
!>
!> `vl`/`vr` (at least `n x n`) receive the left/right eigenvectors; at
!> least one must be present and `side` is derived from which ones are
!> (`'B'` when both). For real types the eigenvectors of a conjugate
!> pair are packed in two consecutive columns as in `mfi_geev`.
!>
!> `select` (at least `n` logicals), when present, restricts the
!> computation to the selected eigenvectors (`howmny` defaults to `'S'`),
!> otherwise all are computed (`'A'`). It is not modified: LAPACK may
!> standardize it for conjugate pairs, so the wrapper works on a copy.
!> With `howmny='B'` the eigenvectors are additionally back-transformed
!> using the Schur vectors supplied in `vl`/`vr` on entry. `m` receives
!> the number of columns computed (0 on a wrapper error).
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_ztrevc(t, vl, vr, select, side, howmny, m, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: t(:,:)
    complex(REAL64), intent(inout), optional, target :: vl(:,:), vr(:,:)
    logical,     intent(in),    optional :: select(:)
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: howmny
    character :: local_howmny
    integer, intent(out), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldt, ldvl, ldvr, mm, allocation_status, deallocation_status
    complex(REAL64), target :: l_vl2(1,1), l_vr2(1,1)
    complex(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    logical, pointer :: local_select(:)
    real(REAL64), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    local_select => null()
    work => null()
    rwork => null()
    local_m = 0
    n = size(t,2)
    ldt = max(1,size(t,1))
    if (size(t,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(select)) then
        if (size(select) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        local_vl => l_vl2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        local_vr => l_vr2
        ldvr = 1
    end if
    if (present(side)) then
        local_side = side
    else if (present(vl) .and. present(vr)) then
        local_side = 'B'
    else if (present(vl)) then
        local_side = 'L'
    else if (present(vr)) then
        local_side = 'R'
    else
        local_info = -1001
        goto 404
    end if
    if ((index('LlBb', local_side) > 0 .and. .not. present(vl)) .or. &
        (index('RrBb', local_side) > 0 .and. .not. present(vr))) then
        local_info = -1001
        goto 404
    end if
    if (present(howmny)) then
        local_howmny = howmny
    else if (present(select)) then
        local_howmny = 'S'
    else
        local_howmny = 'A'
    end if
    if (index('Ss', local_howmny) > 0 .and. .not. present(select)) then
        local_info = -1001
        goto 404
    end if
    mm = n
    allocate(local_select(max(1,n)), work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(select)) then
        local_select(1:n) = select(1:n)
    else
        local_select = .true.
    end if
    call f77_trevc(local_side, local_howmny, local_select, n, t, ldt, local_vl, ldvl, &
                      local_vr, ldvr, mm, local_m, work, rwork, local_info)

    ! Error handling
 404 continue
    if (associated(local_select)) deallocate(local_select, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(m)) m = local_m
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trevc', local_info)
    end if
end subroutine
end module

