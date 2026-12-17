module mfi_lapack_posvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for POSVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_posvx:sposvx]], [[f77_posvx:dposvx]], [[f77_posvx:cposvx]], [[f77_posvx:zposvx]].
interface mfi_posvx
    module procedure :: mfi_sposvx
    module procedure :: mfi_dposvx
    module procedure :: mfi_cposvx
    module procedure :: mfi_zposvx
end interface

contains

!> Modern interface for [[f77_posvx:f77_posvx]].
!> See also: [[mfi_posvx]], [[f77_posvx]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian positive
!> definite matrix and estimates the reciprocal condition number and the
!> forward/backward error bounds of the solution.
!>
!> `a` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `a` or `b`.
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `a`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `af` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is always an output for `fact='N'`/`'E'`;
!> `s` is only set on the `'E'` path (when equilibration triggers), and
!> both are inputs when `fact='F'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sposvx(a, b, x, rcond, uplo, fact, equed, s, af, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: s(:)
    real(REAL32),         intent(inout), optional, target :: af(:,:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:), local_af(:,:)
    real(REAL32), pointer :: local_s(:), local_ferr(:), local_berr(:)
    integer,     pointer :: iwork(:)
    local_af => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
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
    if (size(a,1) < n .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(af)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(af)) then
        if (size(af,1) < n .or. size(af,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_af => af
    else
        allocate(local_af(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldaf = max(1,size(local_af,1))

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

    call f77_posvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                      local_equed, local_s, b, ldb, x, ldx, rcond, local_ferr, &
                      local_berr, work, iwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posvx:f77_posvx]].
!> See also: [[mfi_posvx]], [[f77_posvx]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian positive
!> definite matrix and estimates the reciprocal condition number and the
!> forward/backward error bounds of the solution.
!>
!> `a` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `a` or `b`.
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `a`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `af` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is always an output for `fact='N'`/`'E'`;
!> `s` is only set on the `'E'` path (when equilibration triggers), and
!> both are inputs when `fact='F'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dposvx(a, b, x, rcond, uplo, fact, equed, s, af, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: s(:)
    real(REAL64),         intent(inout), optional, target :: af(:,:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:), local_af(:,:)
    real(REAL64), pointer :: local_s(:), local_ferr(:), local_berr(:)
    integer,     pointer :: iwork(:)
    local_af => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    iwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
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
    if (size(a,1) < n .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(af)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(af)) then
        if (size(af,1) < n .or. size(af,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_af => af
    else
        allocate(local_af(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldaf = max(1,size(local_af,1))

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

    call f77_posvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                      local_equed, local_s, b, ldb, x, ldx, rcond, local_ferr, &
                      local_berr, work, iwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posvx:f77_posvx]].
!> See also: [[mfi_posvx]], [[f77_posvx]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian positive
!> definite matrix and estimates the reciprocal condition number and the
!> forward/backward error bounds of the solution.
!>
!> `a` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `a` or `b`.
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `a`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `af` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is always an output for `fact='N'`/`'E'`;
!> `s` is only set on the `'E'` path (when equilibration triggers), and
!> both are inputs when `fact='F'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cposvx(a, b, x, rcond, uplo, fact, equed, s, af, ferr, berr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL32),         intent(inout), optional, target :: s(:)
    complex(REAL32),         intent(inout), optional, target :: af(:,:)
    real(REAL32),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:), local_af(:,:)
    real(REAL32), pointer :: local_s(:), local_ferr(:), local_berr(:)
    real(REAL32), pointer :: rwork(:)
    local_af => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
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
    if (size(a,1) < n .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(af)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(af)) then
        if (size(af,1) < n .or. size(af,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_af => af
    else
        allocate(local_af(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldaf = max(1,size(local_af,1))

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

    call f77_posvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                      local_equed, local_s, b, ldb, x, ldx, rcond, local_ferr, &
                      local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posvx:f77_posvx]].
!> See also: [[mfi_posvx]], [[f77_posvx]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian positive
!> definite matrix and estimates the reciprocal condition number and the
!> forward/backward error bounds of the solution.
!>
!> `a` and `b` are overwritten when equilibration occurs (`equed` is `'Y'`
!> on exit); `x` receives the solution and must not alias `a` or `b`.
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `a`), `'E'` (equilibrate then factor) or `'F'` (reuse
!> `af` - and `s` when `equed` is `'Y'` - from a previous call, which must
!> then be supplied). `equed` is always an output for `fact='N'`/`'E'`;
!> `s` is only set on the `'E'` path (when equilibration triggers), and
!> both are inputs when `fact='F'`.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the leading minor of order `i` is not positive definite,
!> `n+1`: singular to working precision); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zposvx(a, b, x, rcond, uplo, fact, equed, s, af, ferr, berr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    character,           intent(inout), optional :: equed
    real(REAL64),         intent(inout), optional, target :: s(:)
    complex(REAL64),         intent(inout), optional, target :: af(:,:)
    real(REAL64),         intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: local_equed
    integer :: n, nrhs, lda, ldaf, ldb, ldx, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:), local_af(:,:)
    real(REAL64), pointer :: local_s(:), local_ferr(:), local_berr(:)
    real(REAL64), pointer :: rwork(:)
    local_af => null()
    local_s => null()
    local_ferr => null()
    local_berr => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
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
    if (size(a,1) < n .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(x,1) < n .or. size(x,2) < nrhs) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(af)) then
        local_info = -1001
        goto 404
    end if
    if (index('Ff', local_fact) > 0 .and. .not. present(s) .and. &
        index('Yy', local_equed) > 0) then
        local_info = -1001
        goto 404
    end if

    if (present(af)) then
        if (size(af,1) < n .or. size(af,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_af => af
    else
        allocate(local_af(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    ldaf = max(1,size(local_af,1))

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

    call f77_posvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                      local_equed, local_s, b, ldb, x, ldx, rcond, local_ferr, &
                      local_berr, work, rwork, local_info)

    ! Error handling
 404 continue
    if (present(equed)) equed = local_equed
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posvx', local_info)
    end if
end subroutine
end module

