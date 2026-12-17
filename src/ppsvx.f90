module mfi_lapack_ppsvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PPSVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ppsvx:sppsvx]], [[f77_ppsvx:dppsvx]], [[f77_ppsvx:cppsvx]], [[f77_ppsvx:zppsvx]].
interface mfi_ppsvx
    module procedure :: mfi_sppsvx
    module procedure :: mfi_dppsvx
    module procedure :: mfi_cppsvx
    module procedure :: mfi_zppsvx
end interface

contains

!> Modern interface for [[f77_ppsvx:f77_ppsvx]].
!> See also: [[mfi_ppsvx]], [[f77_ppsvx]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements) and estimates the reciprocal
!> condition number and the forward/backward error bounds.
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `ap` or `b`.
!>
!> `uplo` selects the packed triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `ap`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `afp` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is always an output for `'N'`/`'E'`; `s` is
!> only set on the `'E'` path (when equilibration triggers), and both are
!> inputs when `fact='F'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sppsvx(ap, b, x, rcond, uplo, fact, equed, s, afp, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ap(:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: s(:)
    real(REAL32),         intent(inout), optional, target :: afp(:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, apn, nrhs, ldb, ldx, allocation_status, deallocation_status
    integer(int64) :: npack
    real(REAL32), pointer :: work(:), local_afp(:)
    real(REAL32), pointer :: local_s(:), local_ferr(:), local_berr(:)
    integer,     pointer :: iwork(:)
    local_afp => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afp)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(afp)) then
        if (size(afp) < npack) then
            local_info = -1001
            goto 404
        end if
        local_afp => afp
    else
        allocate(local_afp(max(1,npack)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(s)) then
        if (size(s) < n) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(max(1,n)), stat=allocation_status)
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

    call f77_ppsvx(local_fact, local_uplo, n, nrhs, ap, local_afp, local_equed, &
                      local_s, b, ldb, x, ldx, rcond, local_ferr, local_berr, work, &
                      iwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(afp) .and. associated(local_afp)) &
        deallocate(local_afp, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsvx:f77_ppsvx]].
!> See also: [[mfi_ppsvx]], [[f77_ppsvx]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements) and estimates the reciprocal
!> condition number and the forward/backward error bounds.
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `ap` or `b`.
!>
!> `uplo` selects the packed triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `ap`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `afp` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is always an output for `'N'`/`'E'`; `s` is
!> only set on the `'E'` path (when equilibration triggers), and both are
!> inputs when `fact='F'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dppsvx(ap, b, x, rcond, uplo, fact, equed, s, afp, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ap(:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: s(:)
    real(REAL64),         intent(inout), optional, target :: afp(:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, apn, nrhs, ldb, ldx, allocation_status, deallocation_status
    integer(int64) :: npack
    real(REAL64), pointer :: work(:), local_afp(:)
    real(REAL64), pointer :: local_s(:), local_ferr(:), local_berr(:)
    integer,     pointer :: iwork(:)
    local_afp => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afp)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(afp)) then
        if (size(afp) < npack) then
            local_info = -1001
            goto 404
        end if
        local_afp => afp
    else
        allocate(local_afp(max(1,npack)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(s)) then
        if (size(s) < n) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(max(1,n)), stat=allocation_status)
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

    call f77_ppsvx(local_fact, local_uplo, n, nrhs, ap, local_afp, local_equed, &
                      local_s, b, ldb, x, ldx, rcond, local_ferr, local_berr, work, &
                      iwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(afp) .and. associated(local_afp)) &
        deallocate(local_afp, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsvx:f77_ppsvx]].
!> See also: [[mfi_ppsvx]], [[f77_ppsvx]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements) and estimates the reciprocal
!> condition number and the forward/backward error bounds.
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `ap` or `b`.
!>
!> `uplo` selects the packed triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `ap`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `afp` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is always an output for `'N'`/`'E'`; `s` is
!> only set on the `'E'` path (when equilibration triggers), and both are
!> inputs when `fact='F'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cppsvx(ap, b, x, rcond, uplo, fact, equed, s, afp, ferr, berr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: s(:)
    complex(REAL32),         intent(inout), optional, target :: afp(:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, apn, nrhs, ldb, ldx, allocation_status, deallocation_status
    integer(int64) :: npack
    complex(REAL32), pointer :: work(:), local_afp(:)
    real(REAL32), pointer :: local_s(:), local_ferr(:), local_berr(:)
    real(REAL32), pointer :: rwork(:)
    local_afp => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afp)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(afp)) then
        if (size(afp) < npack) then
            local_info = -1001
            goto 404
        end if
        local_afp => afp
    else
        allocate(local_afp(max(1,npack)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(s)) then
        if (size(s) < n) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(max(1,n)), stat=allocation_status)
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

    call f77_ppsvx(local_fact, local_uplo, n, nrhs, ap, local_afp, local_equed, &
                      local_s, b, ldb, x, ldx, rcond, local_ferr, local_berr, work, &
                      rwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(afp) .and. associated(local_afp)) &
        deallocate(local_afp, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsvx:f77_ppsvx]].
!> See also: [[mfi_ppsvx]], [[f77_ppsvx]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements) and estimates the reciprocal
!> condition number and the forward/backward error bounds.
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `ap` or `b`.
!>
!> `uplo` selects the packed triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `ap`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `afp` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is always an output for `'N'`/`'E'`; `s` is
!> only set on the `'E'` path (when equilibration triggers), and both are
!> inputs when `fact='F'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zppsvx(ap, b, x, rcond, uplo, fact, equed, s, afp, ferr, berr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: s(:)
    complex(REAL64),         intent(inout), optional, target :: afp(:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, apn, nrhs, ldb, ldx, allocation_status, deallocation_status
    integer(int64) :: npack
    complex(REAL64), pointer :: work(:), local_afp(:)
    real(REAL64), pointer :: local_s(:), local_ferr(:), local_berr(:)
    real(REAL64), pointer :: rwork(:)
    local_afp => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    ldx = max(1,size(x,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(fact)) then
        local_fact = fact
    else
        local_fact = 'N'
    end if
    if (present(equed)) then
        local_equed = equed
    else
        local_equed = 'N'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (index('NnEeFf', local_fact) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(afp)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(afp)) then
        if (size(afp) < npack) then
            local_info = -1001
            goto 404
        end if
        local_afp => afp
    else
        allocate(local_afp(max(1,npack)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    if (present(s)) then
        if (size(s) < n) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(max(1,n)), stat=allocation_status)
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

    call f77_ppsvx(local_fact, local_uplo, n, nrhs, ap, local_afp, local_equed, &
                      local_s, b, ldb, x, ldx, rcond, local_ferr, local_berr, work, &
                      rwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(afp) .and. associated(local_afp)) &
        deallocate(local_afp, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsvx', local_info)
    end if
end subroutine
end module

