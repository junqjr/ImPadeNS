!> @file main.f90
!! @brief Program entry point: initialization (MPI, coefficients, inputs) and the time loop.
!! @see navigation

 
! ***********************************************************************
program main
! ***********************************************************************

     use conservedvars_mod
     use refsandpar_mod
     implicit none
    
     integer :: i,j,k
     real    :: start_wtime, end_wtime, run_wtime
    
     call initialize_main()
    
     start_wtime = MPI_WTIME()
    
     call simulate()
    
     end_wtime = MPI_WTIME()
    
     run_wtime = end_wtime - start_wtime
    
     if(myrank==0) write(*,*)
     if(myrank==0) write(*,*) 'Total wall time for this simulation was ', run_wtime
    
     call MPI_FINALIZE(i)

end program main



!> @brief Calls all initialization routines in order (MPI, I/O, coefficients, inputs, time integrator, restart).
subroutine initialize_main()
    implicit none

    ! Initialize mpi
    call mpiinit()

    ! Initialize parallel IO parameters
    call parallelio_init()

    ! Initialize the scheme coefficients
    call padecoeffs_init()

    ! Initialize the Hermite interpolation stencil
    call InterpStencil_init()

    ! Initialize gaussian filter scheme for artificial-Viscosity/diffusivity
    call gaussfilt_init()

    ! Initialize the simulation
    call initialize()

    ! Initialize time integration routines
    call timestep_init()

    ! Initialize restart routines
    call restart_init()

    ! Initialize probe routines
    !call probes_init()

return
end subroutine initialize_main

