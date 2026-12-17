module mfi_lapack_ptsvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PTSVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ptsvx:sptsvx]], [[f77_ptsvx:dptsvx]], [[f77_ptsvx:cptsvx]], [[f77_ptsvx:zptsvx]].
interface mfi_ptsvx
    module procedure :: mfi_sptsvx
    module procedure :: mfi_dptsvx
    module procedure :: mfi_cptsvx
    module procedure :: mfi_zptsvx
end interface

contains

!> Modern interface for [[f77_ptsvx:f77_ptsvx]].
!> See also: [[mfi_ptsvx]], [[f77_ptsvx]].
!> Solves the positive definite tridiagonal system \( A X = B \) and
!> estimates the reciprocal condition number and the forward/backward
!> error bounds.
!>
!> `d` holds the `n` diagonal elements and `e` the `n-1` off-diagonal
!> elements (for complex types `d` is real and `e` complex). Nothing is
!> modified; the solution is returned in `x`.
!>
!> `fact` is `'N'` (default, factor the matrix) or `'F'` (reuse
!> `df`/`ef` from a previous call, which must then be supplied).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sptsvx(d, e, b, x, rcond, fact, df, ef, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: e(:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    real(REAL32), intent(inout), optional, target :: df(:)
    real(REAL32), intent(inout), optional, target :: ef(:)
    real(REAL32), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:), local_ef(:)
    real(REAL32), pointer :: local_df(:), local_ferr(:), local_berr(:)
    local_df => null()
    local_ef => null()
    local_ferr => null()
    local_berr => null()
    work => null()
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
    if (index('NnFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(e) < n-1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(df)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(ef)) then
        local_info = -1001
        goto 404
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

    if (present(ef)) then
        if (size(ef) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_ef => ef
    else
        allocate(local_ef(max(1,n-1)), stat=allocation_status)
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
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_ptsvx(local_fact, n, nrhs, d, e, local_df, local_ef, b, ldb, &
                      x, ldx, rcond, local_ferr, local_berr, work, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(df) .and. associated(local_df)) &
        deallocate(local_df, stat=deallocation_status)
    if (.not. present(ef) .and. associated(local_ef)) &
        deallocate(local_ef, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsvx:f77_ptsvx]].
!> See also: [[mfi_ptsvx]], [[f77_ptsvx]].
!> Solves the positive definite tridiagonal system \( A X = B \) and
!> estimates the reciprocal condition number and the forward/backward
!> error bounds.
!>
!> `d` holds the `n` diagonal elements and `e` the `n-1` off-diagonal
!> elements (for complex types `d` is real and `e` complex). Nothing is
!> modified; the solution is returned in `x`.
!>
!> `fact` is `'N'` (default, factor the matrix) or `'F'` (reuse
!> `df`/`ef` from a previous call, which must then be supplied).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dptsvx(d, e, b, x, rcond, fact, df, ef, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: e(:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    real(REAL64), intent(inout), optional, target :: df(:)
    real(REAL64), intent(inout), optional, target :: ef(:)
    real(REAL64), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:), local_ef(:)
    real(REAL64), pointer :: local_df(:), local_ferr(:), local_berr(:)
    local_df => null()
    local_ef => null()
    local_ferr => null()
    local_berr => null()
    work => null()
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
    if (index('NnFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(e) < n-1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(df)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(ef)) then
        local_info = -1001
        goto 404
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

    if (present(ef)) then
        if (size(ef) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_ef => ef
    else
        allocate(local_ef(max(1,n-1)), stat=allocation_status)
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
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_ptsvx(local_fact, n, nrhs, d, e, local_df, local_ef, b, ldb, &
                      x, ldx, rcond, local_ferr, local_berr, work, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(df) .and. associated(local_df)) &
        deallocate(local_df, stat=deallocation_status)
    if (.not. present(ef) .and. associated(local_ef)) &
        deallocate(local_ef, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsvx:f77_ptsvx]].
!> See also: [[mfi_ptsvx]], [[f77_ptsvx]].
!> Solves the positive definite tridiagonal system \( A X = B \) and
!> estimates the reciprocal condition number and the forward/backward
!> error bounds.
!>
!> `d` holds the `n` diagonal elements and `e` the `n-1` off-diagonal
!> elements (for complex types `d` is real and `e` complex). Nothing is
!> modified; the solution is returned in `x`.
!>
!> `fact` is `'N'` (default, factor the matrix) or `'F'` (reuse
!> `df`/`ef` from a previous call, which must then be supplied).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cptsvx(d, e, b, x, rcond, fact, df, ef, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: e(:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    real(REAL32), intent(inout), optional, target :: df(:)
    complex(REAL32), intent(inout), optional, target :: ef(:)
    real(REAL32), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:), local_ef(:)
    real(REAL32), pointer :: local_df(:), local_ferr(:), local_berr(:)
    real(REAL32), pointer :: rwork(:)
    local_df => null()
    local_ef => null()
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
    if (index('NnFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(e) < n-1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(df)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(ef)) then
        local_info = -1001
        goto 404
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

    if (present(ef)) then
        if (size(ef) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_ef => ef
    else
        allocate(local_ef(max(1,n-1)), stat=allocation_status)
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
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_ptsvx(local_fact, n, nrhs, d, e, local_df, local_ef, b, ldb, &
                      x, ldx, rcond, local_ferr, local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(df) .and. associated(local_df)) &
        deallocate(local_df, stat=deallocation_status)
    if (.not. present(ef) .and. associated(local_ef)) &
        deallocate(local_ef, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsvx:f77_ptsvx]].
!> See also: [[mfi_ptsvx]], [[f77_ptsvx]].
!> Solves the positive definite tridiagonal system \( A X = B \) and
!> estimates the reciprocal condition number and the forward/backward
!> error bounds.
!>
!> `d` holds the `n` diagonal elements and `e` the `n-1` off-diagonal
!> elements (for complex types `d` is real and `e` complex). Nothing is
!> modified; the solution is returned in `x`.
!>
!> `fact` is `'N'` (default, factor the matrix) or `'F'` (reuse
!> `df`/`ef` from a previous call, which must then be supplied).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zptsvx(d, e, b, x, rcond, fact, df, ef, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: e(:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: fact
    character :: local_fact
    real(REAL64), intent(inout), optional, target :: df(:)
    complex(REAL64), intent(inout), optional, target :: ef(:)
    real(REAL64), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:), local_ef(:)
    real(REAL64), pointer :: local_df(:), local_ferr(:), local_berr(:)
    real(REAL64), pointer :: rwork(:)
    local_df => null()
    local_ef => null()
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
    if (index('NnFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(e) < n-1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(df)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(ef)) then
        local_info = -1001
        goto 404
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

    if (present(ef)) then
        if (size(ef) < n-1) then
            local_info = -1001
            goto 404
        end if
        local_ef => ef
    else
        allocate(local_ef(max(1,n-1)), stat=allocation_status)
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
    allocate(work(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    call f77_ptsvx(local_fact, n, nrhs, d, e, local_df, local_ef, b, ldb, &
                      x, ldx, rcond, local_ferr, local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(df) .and. associated(local_df)) &
        deallocate(local_df, stat=deallocation_status)
    if (.not. present(ef) .and. associated(local_ef)) &
        deallocate(local_ef, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsvx', local_info)
    end if
end subroutine
end module

