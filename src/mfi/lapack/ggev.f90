module mfi_lapack_ggev
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GGEV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ggev:sggev]], [[f77_ggev:dggev]], [[f77_ggev:cggev]], [[f77_ggev:zggev]].
interface mfi_ggev
    module procedure :: mfi_sggev
    module procedure :: mfi_dggev
    module procedure :: mfi_cggev
    module procedure :: mfi_zggev
end interface

contains

!> Modern interface for [[f77_ggev:f77_ggev]].
!> See also: [[mfi_ggev]], [[f77_ggev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \). For real types the
!> eigenvalues are \( (alphar(j) + i alphai(j)) / beta(j) \), returned via
!> `alphar`/`alphai`/`beta`; for complex types they are `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `A` and `B` are overwritten. `vl`/`vr` are computed only when present and
!> must be at least `n x n`. For real types, when `alphai(j) > 0` the
!> eigenvector is stored packed: column `j` holds the real part and column
!> `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QZ iteration failed); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sggev(a, b, alphar, alphai, beta, vl, vr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: alphar(:)
    real(REAL32), intent(out) :: alphai(:)
    real(REAL32), intent(out) :: beta(:)
    real(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    local_vl => null()
    local_vr => null()
    work => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    allocation_status = 0
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alphar) < n .or. size(alphai) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggev:f77_ggev]].
!> See also: [[mfi_ggev]], [[f77_ggev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \). For real types the
!> eigenvalues are \( (alphar(j) + i alphai(j)) / beta(j) \), returned via
!> `alphar`/`alphai`/`beta`; for complex types they are `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `A` and `B` are overwritten. `vl`/`vr` are computed only when present and
!> must be at least `n x n`. For real types, when `alphai(j) > 0` the
!> eigenvector is stored packed: column `j` holds the real part and column
!> `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QZ iteration failed); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dggev(a, b, alphar, alphai, beta, vl, vr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: alphar(:)
    real(REAL64), intent(out) :: alphai(:)
    real(REAL64), intent(out) :: beta(:)
    real(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    local_vl => null()
    local_vr => null()
    work => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    allocation_status = 0
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alphar) < n .or. size(alphai) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggev:f77_ggev]].
!> See also: [[mfi_ggev]], [[f77_ggev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \). For real types the
!> eigenvalues are \( (alphar(j) + i alphai(j)) / beta(j) \), returned via
!> `alphar`/`alphai`/`beta`; for complex types they are `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `A` and `B` are overwritten. `vl`/`vr` are computed only when present and
!> must be at least `n x n`. For real types, when `alphai(j) > 0` the
!> eigenvector is stored packed: column `j` holds the real part and column
!> `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QZ iteration failed); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cggev(a, b, alpha, beta, vl, vr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(out) :: alpha(:)
    complex(REAL32), intent(out) :: beta(:)
    complex(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    rwork => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    allocation_status = 0
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alpha) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if
    allocate(rwork(max(1,8*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggev:f77_ggev]].
!> See also: [[mfi_ggev]], [[f77_ggev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \). For real types the
!> eigenvalues are \( (alphar(j) + i alphai(j)) / beta(j) \), returned via
!> `alphar`/`alphai`/`beta`; for complex types they are `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `A` and `B` are overwritten. `vl`/`vr` are computed only when present and
!> must be at least `n x n`. For real types, when `alphai(j) > 0` the
!> eigenvector is stored packed: column `j` holds the real part and column
!> `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QZ iteration failed); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zggev(a, b, alpha, beta, vl, vr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(out) :: alpha(:)
    complex(REAL64), intent(out) :: beta(:)
    complex(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    rwork => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    allocation_status = 0
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alpha) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if
    allocate(rwork(max(1,8*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggev', local_info)
    end if
end subroutine
end module

