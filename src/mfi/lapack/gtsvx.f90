module mfi_lapack_gtsvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GTSVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gtsvx:sgtsvx]], [[f77_gtsvx:dgtsvx]], [[f77_gtsvx:cgtsvx]], [[f77_gtsvx:zgtsvx]].
interface mfi_gtsvx
    module procedure :: mfi_sgtsvx
    module procedure :: mfi_dgtsvx
    module procedure :: mfi_cgtsvx
    module procedure :: mfi_zgtsvx
end interface

contains

!> Modern interface for [[f77_gtsvx:f77_gtsvx]].
!> See also: [[mfi_gtsvx]], [[f77_gtsvx]].
!> Solves the general tridiagonal system \( A X = B \) and estimates the
!> reciprocal condition number and the forward/backward error bounds.
!>
!> `dl`, `d`, `du` hold the `n-1` subdiagonal, `n` diagonal and `n-1`
!> superdiagonal elements. Nothing is modified; the solution is returned
!> in `x`.
!>
!> `fact` is `'N'` (default, factor the matrix) or `'F'` (reuse
!> `dlf`/`df`/`duf`/`du2`/`ipiv` from a previous call, which must then be
!> supplied). `trans` is `'N'` (default), `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sgtsvx(dl, d, du, b, x, rcond, fact, trans, dlf, df, duf, du2, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: dl(:)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: du(:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    real(REAL32), intent(inout), optional, target :: dlf(:), df(:), duf(:), du2(:)
    integer,     intent(inout), optional, target :: ipiv(:)
    real(REAL32), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:), local_dlf(:), local_df(:), local_duf(:), local_du2(:)
    real(REAL32), pointer :: local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    integer,     pointer :: iwork(:)
    local_dlf => null()
    local_df => null()
    local_duf => null()
    local_du2 => null()
    local_ipiv => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(dl) < n-1 .or. size(du) < n-1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0) then
        if (.not. present(dlf) .or. .not. present(df) .or. .not. present(duf) .or. &
            .not. present(du2) .or. .not. present(ipiv)) then
            local_info = -1001
            goto 404
        end if
    end if

    if (present(dlf)) then
        if (size(dlf) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_dlf => dlf
    else
        allocate(local_dlf(max(1,n-1)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(df)) then
        if (size(df) < n) then
            local_info = -1001
            goto 404
        end if
        local_df => df
    else
        allocate(local_df(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(duf)) then
        if (size(duf) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_duf => duf
    else
        allocate(local_duf(max(1,n-1)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(du2)) then
        if (size(du2) < n-2) then
            local_info = -1001
            goto 404
        end if
        local_du2 => du2
    else
        allocate(local_du2(max(1,n-2)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gtsvx(local_fact, local_trans, n, nrhs, dl, d, du, local_dlf, &
                      local_df, local_duf, local_du2, local_ipiv, b, ldb, x, ldx, &
                      rcond, local_ferr, local_berr, work, iwork, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(dlf) .and. associated(local_dlf)) &
        deallocate(local_dlf, stat=deallocation_status)
    if (.not. present(df) .and. associated(local_df)) &
        deallocate(local_df, stat=deallocation_status)
    if (.not. present(duf) .and. associated(local_duf)) &
        deallocate(local_duf, stat=deallocation_status)
    if (.not. present(du2) .and. associated(local_du2)) &
        deallocate(local_du2, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsvx:f77_gtsvx]].
!> See also: [[mfi_gtsvx]], [[f77_gtsvx]].
!> Solves the general tridiagonal system \( A X = B \) and estimates the
!> reciprocal condition number and the forward/backward error bounds.
!>
!> `dl`, `d`, `du` hold the `n-1` subdiagonal, `n` diagonal and `n-1`
!> superdiagonal elements. Nothing is modified; the solution is returned
!> in `x`.
!>
!> `fact` is `'N'` (default, factor the matrix) or `'F'` (reuse
!> `dlf`/`df`/`duf`/`du2`/`ipiv` from a previous call, which must then be
!> supplied). `trans` is `'N'` (default), `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dgtsvx(dl, d, du, b, x, rcond, fact, trans, dlf, df, duf, du2, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: dl(:)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: du(:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    real(REAL64), intent(inout), optional, target :: dlf(:), df(:), duf(:), du2(:)
    integer,     intent(inout), optional, target :: ipiv(:)
    real(REAL64), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:), local_dlf(:), local_df(:), local_duf(:), local_du2(:)
    real(REAL64), pointer :: local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    integer,     pointer :: iwork(:)
    local_dlf => null()
    local_df => null()
    local_duf => null()
    local_du2 => null()
    local_ipiv => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(dl) < n-1 .or. size(du) < n-1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0) then
        if (.not. present(dlf) .or. .not. present(df) .or. .not. present(duf) .or. &
            .not. present(du2) .or. .not. present(ipiv)) then
            local_info = -1001
            goto 404
        end if
    end if

    if (present(dlf)) then
        if (size(dlf) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_dlf => dlf
    else
        allocate(local_dlf(max(1,n-1)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(df)) then
        if (size(df) < n) then
            local_info = -1001
            goto 404
        end if
        local_df => df
    else
        allocate(local_df(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(duf)) then
        if (size(duf) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_duf => duf
    else
        allocate(local_duf(max(1,n-1)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(du2)) then
        if (size(du2) < n-2) then
            local_info = -1001
            goto 404
        end if
        local_du2 => du2
    else
        allocate(local_du2(max(1,n-2)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gtsvx(local_fact, local_trans, n, nrhs, dl, d, du, local_dlf, &
                      local_df, local_duf, local_du2, local_ipiv, b, ldb, x, ldx, &
                      rcond, local_ferr, local_berr, work, iwork, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(dlf) .and. associated(local_dlf)) &
        deallocate(local_dlf, stat=deallocation_status)
    if (.not. present(df) .and. associated(local_df)) &
        deallocate(local_df, stat=deallocation_status)
    if (.not. present(duf) .and. associated(local_duf)) &
        deallocate(local_duf, stat=deallocation_status)
    if (.not. present(du2) .and. associated(local_du2)) &
        deallocate(local_du2, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsvx:f77_gtsvx]].
!> See also: [[mfi_gtsvx]], [[f77_gtsvx]].
!> Solves the general tridiagonal system \( A X = B \) and estimates the
!> reciprocal condition number and the forward/backward error bounds.
!>
!> `dl`, `d`, `du` hold the `n-1` subdiagonal, `n` diagonal and `n-1`
!> superdiagonal elements. Nothing is modified; the solution is returned
!> in `x`.
!>
!> `fact` is `'N'` (default, factor the matrix) or `'F'` (reuse
!> `dlf`/`df`/`duf`/`du2`/`ipiv` from a previous call, which must then be
!> supplied). `trans` is `'N'` (default), `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cgtsvx(dl, d, du, b, x, rcond, fact, trans, dlf, df, duf, du2, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: dl(:)
    complex(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: du(:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    complex(REAL32), intent(inout), optional, target :: dlf(:), df(:), duf(:), du2(:)
    integer,     intent(inout), optional, target :: ipiv(:)
    real(REAL32), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:), local_dlf(:), local_df(:), local_duf(:), local_du2(:)
    real(REAL32), pointer :: local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    real(REAL32), pointer :: rwork(:)
    local_dlf => null()
    local_df => null()
    local_duf => null()
    local_du2 => null()
    local_ipiv => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(dl) < n-1 .or. size(du) < n-1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0) then
        if (.not. present(dlf) .or. .not. present(df) .or. .not. present(duf) .or. &
            .not. present(du2) .or. .not. present(ipiv)) then
            local_info = -1001
            goto 404
        end if
    end if

    if (present(dlf)) then
        if (size(dlf) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_dlf => dlf
    else
        allocate(local_dlf(max(1,n-1)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(df)) then
        if (size(df) < n) then
            local_info = -1001
            goto 404
        end if
        local_df => df
    else
        allocate(local_df(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(duf)) then
        if (size(duf) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_duf => duf
    else
        allocate(local_duf(max(1,n-1)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(du2)) then
        if (size(du2) < n-2) then
            local_info = -1001
            goto 404
        end if
        local_du2 => du2
    else
        allocate(local_du2(max(1,n-2)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gtsvx(local_fact, local_trans, n, nrhs, dl, d, du, local_dlf, &
                      local_df, local_duf, local_du2, local_ipiv, b, ldb, x, ldx, &
                      rcond, local_ferr, local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(dlf) .and. associated(local_dlf)) &
        deallocate(local_dlf, stat=deallocation_status)
    if (.not. present(df) .and. associated(local_df)) &
        deallocate(local_df, stat=deallocation_status)
    if (.not. present(duf) .and. associated(local_duf)) &
        deallocate(local_duf, stat=deallocation_status)
    if (.not. present(du2) .and. associated(local_du2)) &
        deallocate(local_du2, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsvx:f77_gtsvx]].
!> See also: [[mfi_gtsvx]], [[f77_gtsvx]].
!> Solves the general tridiagonal system \( A X = B \) and estimates the
!> reciprocal condition number and the forward/backward error bounds.
!>
!> `dl`, `d`, `du` hold the `n-1` subdiagonal, `n` diagonal and `n-1`
!> superdiagonal elements. Nothing is modified; the solution is returned
!> in `x`.
!>
!> `fact` is `'N'` (default, factor the matrix) or `'F'` (reuse
!> `dlf`/`df`/`duf`/`du2`/`ipiv` from a previous call, which must then be
!> supplied). `trans` is `'N'` (default), `'T'` or `'C'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `U(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zgtsvx(dl, d, du, b, x, rcond, fact, trans, dlf, df, duf, du2, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: dl(:)
    complex(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: du(:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    character, intent(in), optional :: trans
    character :: local_trans
    complex(REAL64), intent(inout), optional, target :: dlf(:), df(:), duf(:), du2(:)
    integer,     intent(inout), optional, target :: ipiv(:)
    real(REAL64), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:), local_dlf(:), local_df(:), local_duf(:), local_du2(:)
    real(REAL64), pointer :: local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    real(REAL64), pointer :: rwork(:)
    local_dlf => null()
    local_df => null()
    local_duf => null()
    local_du2 => null()
    local_ipiv => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnTtCc', local_trans) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(dl) < n-1 .or. size(du) < n-1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0) then
        if (.not. present(dlf) .or. .not. present(df) .or. .not. present(duf) .or. &
            .not. present(du2) .or. .not. present(ipiv)) then
            local_info = -1001
            goto 404
        end if
    end if

    if (present(dlf)) then
        if (size(dlf) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_dlf => dlf
    else
        allocate(local_dlf(max(1,n-1)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(df)) then
        if (size(df) < n) then
            local_info = -1001
            goto 404
        end if
        local_df => df
    else
        allocate(local_df(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(duf)) then
        if (size(duf) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_duf => duf
    else
        allocate(local_duf(max(1,n-1)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(du2)) then
        if (size(du2) < n-2) then
            local_info = -1001
            goto 404
        end if
        local_du2 => du2
    else
        allocate(local_du2(max(1,n-2)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(ferr)) then
        if (size(ferr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_ferr => ferr
    else
        allocate(local_ferr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(berr)) then
        if (size(berr) < nrhs) then
            local_info = -1001
            goto 404
        end if
        local_berr => berr
    else
        allocate(local_berr(max(1,nrhs)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_gtsvx(local_fact, local_trans, n, nrhs, dl, d, du, local_dlf, &
                      local_df, local_duf, local_du2, local_ipiv, b, ldb, x, ldx, &
                      rcond, local_ferr, local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(dlf) .and. associated(local_dlf)) &
        deallocate(local_dlf, stat=deallocation_status)
    if (.not. present(df) .and. associated(local_df)) &
        deallocate(local_df, stat=deallocation_status)
    if (.not. present(duf) .and. associated(local_duf)) &
        deallocate(local_duf, stat=deallocation_status)
    if (.not. present(du2) .and. associated(local_du2)) &
        deallocate(local_du2, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsvx', local_info)
    end if
end subroutine
end module

