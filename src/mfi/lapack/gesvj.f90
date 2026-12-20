module mfi_lapack_gesvj
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GESVJ.
!> Supports s, d.
!> See also:
!> [[f77_gesvj:sgesvj]], [[f77_gesvj:dgesvj]].
interface mfi_gesvj
    module procedure :: mfi_sgesvj
    module procedure :: mfi_dgesvj
end interface

contains

!> Modern interface for [[f77_gesvj:f77_gesvj]].
!> See also: [[mfi_gesvj]], [[f77_gesvj]].
!> Computes the SVD \( A = U \Sigma V^T \) of a real `m x n` matrix
!> (`m >= n`) with the Jacobi method. `sva` receives the singular values
!> in descending order; when `v` is present the `n x n` matrix of right
!> singular vectors is stored in it. With `jobu = 'U'` (the default) `a`
!> is overwritten with the leading `n` columns of \( U \).
!>
!> `joba` (default `'G'`) selects the input shape: `'G'` general, `'L'`
!> lower triangular, `'U'` upper triangular. `jobu` is `'U'` (default)
!> or `'N'`. LAPACK may return the singular values in factored form
!> (`scale * sva`) for extreme spectra; the wrapper applies the factor, so
!> `sva` holds the actual values (which may overflow to infinity).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the Jacobi iteration did not converge); MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_sgesvj(a, sva, joba, jobu, v, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: sva(:)
    character, intent(in), optional :: joba
    character :: local_joba
    character, intent(in), optional :: jobu
    character :: local_jobu
    real(REAL32), intent(out), optional, target :: v(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobv
    integer :: m, n, lda, ldv, mv, lwork, allocation_status, deallocation_status
    real(REAL32), target :: s_work(1), l_v2(1,1)
    real(REAL32), pointer :: local_v(:,:), work(:)
    local_v => null()
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (m < n .or. size(sva) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(joba)) then
        local_joba = joba
    else
        local_joba = 'G'
    end if
    if (present(jobu)) then
        local_jobu = jobu
    else
        local_jobu = 'U'
    end if
    if (index('UuNn', local_jobu) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(v)) then
        if (size(v,1) < n .or. size(v,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_v => v
        ldv = max(1,size(v,1))
        jobv = 'V'
        mv = n
    else
        local_v => l_v2
        ldv = 1
        jobv = 'N'
        mv = 0
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesvj(local_joba, local_jobu, jobv, m, n, a, lda, sva, mv, local_v, ldv, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(s_work(1)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesvj(local_joba, local_jobu, jobv, m, n, a, lda, sva, mv, local_v, ldv, &
                          work, lwork, local_info)
        if (n > 0 .and. local_info >= 0 .and. work(1) /= 1.0_wp) sva(1:n) = work(1) * sva(1:n)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvj', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvj:f77_gesvj]].
!> See also: [[mfi_gesvj]], [[f77_gesvj]].
!> Computes the SVD \( A = U \Sigma V^T \) of a real `m x n` matrix
!> (`m >= n`) with the Jacobi method. `sva` receives the singular values
!> in descending order; when `v` is present the `n x n` matrix of right
!> singular vectors is stored in it. With `jobu = 'U'` (the default) `a`
!> is overwritten with the leading `n` columns of \( U \).
!>
!> `joba` (default `'G'`) selects the input shape: `'G'` general, `'L'`
!> lower triangular, `'U'` upper triangular. `jobu` is `'U'` (default)
!> or `'N'`. LAPACK may return the singular values in factored form
!> (`scale * sva`) for extreme spectra; the wrapper applies the factor, so
!> `sva` holds the actual values (which may overflow to infinity).
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the Jacobi iteration did not converge); MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper
!> argument).
pure subroutine mfi_dgesvj(a, sva, joba, jobu, v, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: sva(:)
    character, intent(in), optional :: joba
    character :: local_joba
    character, intent(in), optional :: jobu
    character :: local_jobu
    real(REAL64), intent(out), optional, target :: v(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobv
    integer :: m, n, lda, ldv, mv, lwork, allocation_status, deallocation_status
    real(REAL64), target :: s_work(1), l_v2(1,1)
    real(REAL64), pointer :: local_v(:,:), work(:)
    local_v => null()
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (m < n .or. size(sva) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(joba)) then
        local_joba = joba
    else
        local_joba = 'G'
    end if
    if (present(jobu)) then
        local_jobu = jobu
    else
        local_jobu = 'U'
    end if
    if (index('UuNn', local_jobu) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(v)) then
        if (size(v,1) < n .or. size(v,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_v => v
        ldv = max(1,size(v,1))
        jobv = 'V'
        mv = n
    else
        local_v => l_v2
        ldv = 1
        jobv = 'N'
        mv = 0
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesvj(local_joba, local_jobu, jobv, m, n, a, lda, sva, mv, local_v, ldv, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(s_work(1)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesvj(local_joba, local_jobu, jobv, m, n, a, lda, sva, mv, local_v, ldv, &
                          work, lwork, local_info)
        if (n > 0 .and. local_info >= 0 .and. work(1) /= 1.0_wp) sva(1:n) = work(1) * sva(1:n)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvj', local_info)
    end if
end subroutine
end module

