module mfi_lapack_sysvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYSVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_sysvx:ssysvx]], [[f77_sysvx:dsysvx]], [[f77_sysvx:csysvx]], [[f77_sysvx:zsysvx]].
interface mfi_sysvx
    module procedure :: mfi_ssysvx
    module procedure :: mfi_dsysvx
    module procedure :: mfi_csysvx
    module procedure :: mfi_zsysvx
end interface

contains

!> Modern interface for [[f77_sysvx:f77_sysvx]].
!> See also: [[mfi_sysvx]], [[f77_sysvx]].
!> Solves the linear system \( A X = B \) for a symmetric (or complex
!> symmetric) matrix and estimates the reciprocal condition number and the
!> forward/backward error bounds of the solution.
!>
!> `a` is not modified; `b` is not modified either, the solution is returned
!> in `x` (which must not alias `a` or `b`).
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `a`) or `'F'` (reuse `af`/`ipiv` from a previous call,
!> which must then be supplied).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `D(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_ssysvx(a, b, x, rcond, uplo, fact, af, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: b(:,:)
    real(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    real(REAL32), intent(inout), optional, target :: af(:,:)
    integer,     intent(inout), optional, target :: ipiv(:)
    real(REAL32), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:), local_af(:,:)
    real(REAL32), pointer :: local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    real(REAL32) :: s_work(1)
    integer :: s_iwork(1)
    integer, pointer :: iwork(:)
    local_af => null()
    local_ipiv => null()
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
    if (index('Ff', local_fact) > 0 .and. .not. present(ipiv)) then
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
    allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                      local_ipiv, b, ldb, x, ldx, rcond, local_ferr, local_berr, &
                      s_work, lwork, s_iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                          local_ipiv, b, ldb, x, ldx, rcond, local_ferr, local_berr, &
                          work, lwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysvx:f77_sysvx]].
!> See also: [[mfi_sysvx]], [[f77_sysvx]].
!> Solves the linear system \( A X = B \) for a symmetric (or complex
!> symmetric) matrix and estimates the reciprocal condition number and the
!> forward/backward error bounds of the solution.
!>
!> `a` is not modified; `b` is not modified either, the solution is returned
!> in `x` (which must not alias `a` or `b`).
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `a`) or `'F'` (reuse `af`/`ipiv` from a previous call,
!> which must then be supplied).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `D(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dsysvx(a, b, x, rcond, uplo, fact, af, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: b(:,:)
    real(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    real(REAL64), intent(inout), optional, target :: af(:,:)
    integer,     intent(inout), optional, target :: ipiv(:)
    real(REAL64), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:), local_af(:,:)
    real(REAL64), pointer :: local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    real(REAL64) :: s_work(1)
    integer :: s_iwork(1)
    integer, pointer :: iwork(:)
    local_af => null()
    local_ipiv => null()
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
    if (index('Ff', local_fact) > 0 .and. .not. present(ipiv)) then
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
    allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                      local_ipiv, b, ldb, x, ldx, rcond, local_ferr, local_berr, &
                      s_work, lwork, s_iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                          local_ipiv, b, ldb, x, ldx, rcond, local_ferr, local_berr, &
                          work, lwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysvx:f77_sysvx]].
!> See also: [[mfi_sysvx]], [[f77_sysvx]].
!> Solves the linear system \( A X = B \) for a symmetric (or complex
!> symmetric) matrix and estimates the reciprocal condition number and the
!> forward/backward error bounds of the solution.
!>
!> `a` is not modified; `b` is not modified either, the solution is returned
!> in `x` (which must not alias `a` or `b`).
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `a`) or `'F'` (reuse `af`/`ipiv` from a previous call,
!> which must then be supplied).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `D(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_csysvx(a, b, x, rcond, uplo, fact, af, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(in) :: b(:,:)
    complex(REAL32), intent(out) :: x(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    complex(REAL32), intent(inout), optional, target :: af(:,:)
    integer,     intent(inout), optional, target :: ipiv(:)
    real(REAL32), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:), local_af(:,:)
    real(REAL32), pointer :: local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    complex(REAL32) :: s_work(1)
    real(REAL32) :: s_rwork(1)
    real(REAL32), pointer :: rwork(:)
    local_af => null()
    local_ipiv => null()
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
    if (index('Ff', local_fact) > 0 .and. .not. present(ipiv)) then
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
    allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                      local_ipiv, b, ldb, x, ldx, rcond, local_ferr, local_berr, &
                      s_work, lwork, s_rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                          local_ipiv, b, ldb, x, ldx, rcond, local_ferr, local_berr, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysvx:f77_sysvx]].
!> See also: [[mfi_sysvx]], [[f77_sysvx]].
!> Solves the linear system \( A X = B \) for a symmetric (or complex
!> symmetric) matrix and estimates the reciprocal condition number and the
!> forward/backward error bounds of the solution.
!>
!> `a` is not modified; `b` is not modified either, the solution is returned
!> in `x` (which must not alias `a` or `b`).
!>
!> `uplo` selects the stored triangle (`'U'` by default). `fact` is `'N'`
!> (default, factor `a`) or `'F'` (reuse `af`/`ipiv` from a previous call,
!> which must then be supplied).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: `D(i,i)` is zero, `n+1`: singular to working precision);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zsysvx(a, b, x, rcond, uplo, fact, af, ipiv, ferr, berr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(in) :: b(:,:)
    complex(REAL64), intent(out) :: x(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: fact
    character :: local_fact
    complex(REAL64), intent(inout), optional, target :: af(:,:)
    integer,     intent(inout), optional, target :: ipiv(:)
    real(REAL64), intent(out),   optional, target :: ferr(:), berr(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldaf, ldb, ldx, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:), local_af(:,:)
    real(REAL64), pointer :: local_ferr(:), local_berr(:)
    integer,     pointer :: local_ipiv(:)
    complex(REAL64) :: s_work(1)
    real(REAL64) :: s_rwork(1)
    real(REAL64), pointer :: rwork(:)
    local_af => null()
    local_ipiv => null()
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
    if (index('Ff', local_fact) > 0 .and. .not. present(ipiv)) then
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
    allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                      local_ipiv, b, ldb, x, ldx, rcond, local_ferr, local_berr, &
                      s_work, lwork, s_rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysvx(local_fact, local_uplo, n, nrhs, a, lda, local_af, ldaf, &
                          local_ipiv, b, ldb, x, ldx, rcond, local_ferr, local_berr, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(af) .and. associated(local_af)) &
        deallocate(local_af, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (.not. present(ferr) .and. associated(local_ferr)) &
        deallocate(local_ferr, stat=deallocation_status)
    if (.not. present(berr) .and. associated(local_berr)) &
        deallocate(local_berr, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysvx', local_info)
    end if
end subroutine
end module

