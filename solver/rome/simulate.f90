!> @file simulate.f90
!! @brief Time loop: time step, outputs, restarts, NaN handling.
!! @see time_step


!=======================================================================
!> @brief Main time loop: time step, outputs, restart files, wall-clock limit.
subroutine simulate()

    use mpicomms_mod 
    use inflowpars_mod
    use refsandpar_mod
    use models_mod, only: useslurm
    use mpidefs_mod
    use griddefs_mod, only: grids, Ngrid
    implicit none
    integer :: it, foundNaN
    
    character(8)  :: dateOut
    character(10) :: timeOut
    character(5)  :: zoneOut
    integer,dimension(8) :: valuesOut
    real, parameter :: tol = 1e-11
    logical :: logical_aux
    real :: total_time_sim
    integer(8) :: start_count, rate, stop_count

    ! Write initial solution
    if (iter_start==1) call writeout("qout",0, 0, 0)
    if (iter_start==1) call writeoutavg2D("qout",0, 0, 0)
    if (iter_start==1 .and. writeFunc) call writeout("func",0, 10, 0)
    
    total_time_sim = 0
    foundNaN = 0
    sim_time = sim_time_input ! Simulation time
    logical_aux = .false.
    
    if (myrank == 0) open(666,file='lis_file.txt')
 
    do while (time.lt.sim_time) 
        

        if (myrank == 0) then
          call system_clock(count=start_count, count_rate=rate)
          
          write(*,*) 
          write(*,*) ' Iteration = ', iteration
          call system('date')
          write(*,*) ' Time = ', time
          write(*,*) ' dt = ', dt
          write(*,*) ' Re = ', Re*Ma
          write(*,*) ' Ma = ', Ma
          write(*,*) ' Total sim. time = ', total_time_sim      

          write(666,*) 
          write(666,*) ' Iteration = ', iteration
          write(666,*) ' Time = ', time
          write(666,*) ' dt = ', dt
          write(666,*) ' Re = ', Re*Ma
          write(666,*) ' Ma = ', Ma
          write(666,*) ' Total sim. time = ', total_time_sim

          
          ! using keyword arguments
          call date_and_time(dateOut,timeOut,zoneOut,valuesOut)
          call date_and_time(DATE=dateOut,ZONE=zoneOut)
          call date_and_time(TIME=timeOut)
          call date_and_time(VALUES=valuesOut)
          write(666, '(a,2x,a,2x,a)') dateOut, timeOut, zoneOut
          !write(666, '(8i5)') valuesOut

        endif

!        ! Initialize inflow disturbances
!        if (chFST) then
!            call gendist_init(Nzp(1), Lx_inflow, Ly_inflow, nf_inflow, if_inflow, MPI_X_COMM, MPI_Z_COMM)
!            chFST   = .false.
!            changed = .true.
!        endif
   
        ! Find maximum CFL and evaluate the timestep of the next iteration
        if (fact_CFL .ge. 0.0) then
           call eval_timestep()
        endif
        
        ! Solve the Navier-Stokes equations !
        call timestep(iteration, foundNaN)
 
        if(foundNaN /= 0) then
           if(myrank==0) write(*,*) ' **********************************************************'
           if(myrank==0) write(*,*) '  NaN detected at iteration ', it, ' stopping simulation.'
           if(myrank==0) write(*,*) '  Solution at previous iteration dumped in qout.dat.'
           if(myrank==0) write(*,*) ' **********************************************************'

           call writeout("qout", -1, 0, 0)
           if (writeFunc) call writeout("func", -1, 10, 0)
           goto 100
        endif

        ! Write flow solution
        if(  dabs(time-(lastOutTime+fresultOut)).le.tol )then
            index_qout = index_qout + 1 ! The index must be updated before calling the subroutine!
            call writeout("qout",index_qout, 0, 0)
            !call writeout("func",index_qout, 10, 0)
            lastOutTime = time
        endif

        !! Write restart file 
        !if (useSlurm) then
        !  if (myrank==0) then
        !    call system('sh tempo.sh')
        !  end if
        !end if

        if (mod(iteration,frestart) == 0) then 
           if (writeFunc) call writeout("func",index_qout, 10, 0)
           call write_restart()
        end if 
        
        !! new RSTFILE saving without slurm iterations
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
        if (myrank == 0) then
          if (total_simulation_time .le. total_time_sim) logical_aux = .true. 
          !write(*,*) 'logical_aux = ',logical_aux
        end if
        
        call MPI_BCAST(logical_aux,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
        if (logical_aux .eqv. .true.) then
           !write(*,*) ' Entrou logical_aux'
           if (writeFunc) call writeout("func",index_qout, 10, 0)
           !write(*,*) ' salvou func'
           call write_restart()
           !write(*,*) ' salvou rstfile'
           call MPI_BARRIER(MPI_COMM_WORLD,ierr)
           !write(*,*) ' morreu'
           stop
        end if  
         


        inquire(file='RESTART',exist=logical_aux)
        if (logical_aux .eqv. .true.) then
          if (writeFunc) call writeout("func",index_qout, 10, 0)
          call write_restart()
          call MPI_BARRIER(MPI_COMM_WORLD,ierr)
          stop
        end if


        ! Write spanwise flow solution and probes
        if(  dabs(time-(lastOutTime2D+fresult2DOut)).le.tol )then
              index_qout2D = index_qout2D + 1 ! The index must be updated before calling the subroutine!
              ! span-averaged 2-D files: always for 2-D runs (nz = 1, e.g. Degrez),
              ! otherwise only when the span is split (pz > 1)
              if (pz > 1 .or. maxval(grids(1:Ngrid)%nz) == 1) then
                call writeoutavg2D("qout",index_qout2D, 0, 0)
                !call probe()
              end if
              lastOutTime2D = time
        endif

        ! Update iteration !
        iteration = iteration+1
        if (myrank == 0) call system_clock(count=stop_count)
        if (myrank == 0) total_time_sim = total_time_sim +(real(max(stop_count - start_count,8))/real(rate))
    enddo
    if (myrank == 0) close(666)
    

100   return
end subroutine simulate


