import { shallowReadonly, shallowRef } from 'vue'

export const REX = {
  body: 'M88 0h48v4h-48zM84 4h56v4h-56zM80 8h20v4h-20zM108 8h36v4h-36zM80 12h20v4h-20zM108 12h36v4h-36zM80 16h20v4h-20zM108 16h36v4h-36zM80 20h64v4h-64zM80 24h48v4h-48zM80 28h36v4h-36zM80 32h56v4h-56zM84 36h48v4h-48zM80 40h36v4h-36zM76 44h36v4h-36zM72 48h40v4h-40zM68 52h48v4h-48zM60 56h56v4h-56zM52 60h76v4h-76zM44 64h88v4h-88zM36 68h84v4h-84zM124 68h8v4h-8zM28 72h92v4h-92zM20 76h96v4h-96zM12 80h100v4h-100zM8 84h32v4h-32zM48 84h64v4h-64zM0 88h20v4h-20zM56 88h52v4h-52zM60 92h44v4h-44z',
  left: 'M60 96h16v4h-16zM60 100h12v4h-12zM60 104h12v4h-12zM52 108h24v4h-24z',
  right: 'M88 96h16v4h-16zM88 100h12v4h-12zM88 104h12v4h-12zM88 108h24v4h-24z',
} as const

interface Drawing {
  width: number
  height: number
  path: string
}

export const DINO_DRAWINGS = {
  rex: {
    width: 144,
    height: 112,
    path: REX.body + REX.left + REX.right,
  },
  triceratops: {
    width: 152,
    height: 68,
    path: 'M116 0h4v4h-4zM56 4h24v4h-24zM112 4h8v4h-8zM48 8h52v4h-52zM112 8h8v4h-8zM44 12h80v4h-80zM40 16h112v4h-112zM36 20h116v4h-116zM32 24h100v4h-100zM28 28h108v4h-108zM24 32h112v4h-112zM20 36h84v4h-84zM116 36h24v4h-24zM16 40h16v4h-16zM44 40h60v4h-60zM124 40h16v4h-16zM4 44h20v4h-20zM44 44h56v4h-56zM124 44h16v4h-16zM0 48h8v4h-8zM44 48h20v4h-20zM80 48h20v4h-20zM132 48h4v4h-4zM40 52h24v4h-24zM80 52h20v4h-20zM40 56h8v4h-8zM56 56h8v4h-8zM80 56h8v4h-8zM92 56h8v4h-8zM36 60h8v4h-8zM60 60h8v4h-8zM80 60h8v4h-8zM96 60h8v4h-8zM40 64h8v4h-8zM64 64h8v4h-8zM84 64h8v4h-8zM96 64h8v4h-8z',
  },
  parasaurolophus: {
    width: 152,
    height: 68,
    path: 'M40 0h44v4h-44zM24 4h72v4h-72zM12 8h96v4h-96zM120 8h12v4h-12zM0 12h112v4h-112zM128 12h12v4h-12zM40 16h76v4h-76zM136 16h8v4h-8zM52 20h72v4h-72zM132 20h16v4h-16zM56 24h92v4h-92zM60 28h92v4h-92zM60 32h80v4h-80zM68 36h68v4h-68zM72 40h60v4h-60zM72 44h8v4h-8zM84 44h8v4h-8zM100 44h20v4h-20zM68 48h8v4h-8zM84 48h8v4h-8zM100 48h16v4h-16zM64 52h8v4h-8zM84 52h4v4h-4zM100 52h8v4h-8zM112 52h4v4h-4zM64 56h4v4h-4zM84 56h8v4h-8zM100 56h4v4h-4zM112 56h4v4h-4zM64 60h4v4h-4zM88 60h4v4h-4zM100 60h4v4h-4zM112 60h8v4h-8zM64 64h8v4h-8zM88 64h8v4h-8zM100 64h4v4h-4zM112 64h8v4h-8z',
  },
  carnotaurus: {
    width: 188,
    height: 88,
    path: 'M164 0h20v4h-20zM156 4h28v4h-28zM68 8h64v4h-64zM152 8h36v4h-36zM28 12h160v4h-160zM8 16h168v4h-168zM0 20h12v4h-12zM32 20h148v4h-148zM64 24h96v4h-96zM80 28h76v4h-76zM88 32h60v4h-60zM92 36h48v4h-48zM96 40h32v4h-32zM96 44h24v4h-24zM92 48h28v4h-28zM84 52h16v4h-16zM108 52h8v4h-8zM84 56h8v4h-8zM108 56h8v4h-8zM84 60h8v4h-8zM108 60h8v4h-8zM84 64h4v4h-4zM108 64h12v4h-12zM80 68h16v4h-16zM112 68h8v4h-8zM84 72h12v4h-12zM112 72h8v4h-8zM116 76h8v4h-8zM116 80h16v4h-16zM120 84h12v4h-12z',
  },
  ankylosaurus: {
    width: 176,
    height: 52,
    path: 'M56 0h8v4h-8zM68 0h4v4h-4zM48 4h32v4h-32zM36 8h64v4h-64zM28 12h80v4h-80zM20 16h100v4h-100zM4 20h124v4h-124zM0 24h136v4h-136zM0 28h8v4h-8zM20 28h124v4h-124zM28 32h64v4h-64zM124 32h52v4h-52zM32 36h8v4h-8zM76 36h8v4h-8zM32 40h8v4h-8zM80 40h4v4h-4zM32 44h8v4h-8zM80 44h4v4h-4zM32 48h4v4h-4zM80 48h4v4h-4z',
  },
  spinosaurus: {
    width: 192,
    height: 84,
    path: 'M164 0h28v4h-28zM160 4h32v4h-32zM156 8h32v4h-32zM104 12h44v4h-44zM156 12h24v4h-24zM100 16h52v4h-52zM156 16h20v4h-20zM100 20h72v4h-72zM96 24h76v4h-76zM96 28h76v4h-76zM96 32h76v4h-76zM96 36h76v4h-76zM96 40h72v4h-72zM92 44h72v4h-72zM92 48h72v4h-72zM84 52h80v4h-80zM80 56h68v4h-68zM152 56h4v4h-4zM164 56h8v4h-8zM44 60h88v4h-88zM152 60h8v4h-8zM168 60h4v4h-4zM28 64h100v4h-100zM152 64h4v4h-4zM16 68h80v4h-80zM104 68h8v4h-8zM120 68h8v4h-8zM4 72h80v4h-80zM104 72h4v4h-4zM120 72h8v4h-8zM0 76h72v4h-72zM100 76h4v4h-4zM124 76h4v4h-4zM0 80h52v4h-52zM100 80h8v4h-8zM124 80h12v4h-12z',
  },
  allosaurus: {
    width: 184,
    height: 80,
    path: 'M160 0h16v4h-16zM156 4h24v4h-24zM156 8h28v4h-28zM148 12h36v4h-36zM112 16h68v4h-68zM100 20h68v4h-68zM176 20h4v4h-4zM96 24h68v4h-68zM88 28h72v4h-72zM84 32h72v4h-72zM76 36h76v4h-76zM0 40h24v4h-24zM68 40h76v4h-76zM20 44h112v4h-112zM136 44h8v4h-8zM28 48h60v4h-60zM108 48h20v4h-20zM136 48h8v4h-8zM40 52h36v4h-36zM108 52h16v4h-16zM104 56h20v4h-20zM104 60h8v4h-8zM116 60h4v4h-4zM104 64h4v4h-4zM116 64h4v4h-4zM104 68h4v4h-4zM116 68h4v4h-4zM104 72h4v4h-4zM116 72h8v4h-8zM100 76h32v4h-32z',
  },
  upright: {
    width: 96,
    height: 96,
    path: 'M52 0h36v4h-36zM48 4h48v4h-48zM44 8h16v4h-16zM64 8h32v4h-32zM44 12h52v4h-52zM44 16h52v4h-52zM44 20h32v4h-32zM40 24h44v4h-44zM40 28h48v4h-48zM40 32h44v4h-44zM36 36h32v4h-32zM28 40h36v4h-36zM20 44h44v4h-44zM16 48h52v4h-52zM8 52h68v4h-68zM0 56h64v4h-64zM72 56h4v4h-4zM8 60h56v4h-56zM16 64h48v4h-48zM20 68h40v4h-40zM24 72h32v4h-32zM24 76h32v4h-32zM24 80h12v4h-12zM48 80h8v4h-8zM24 84h8v4h-8zM48 84h12v4h-12zM20 88h12v4h-12zM48 88h24v4h-24zM20 92h12v4h-12zM52 92h16v4h-16z',
  },
  raptor: {
    width: 160,
    height: 48,
    path: 'M136 0h16v4h-16zM132 4h24v4h-24zM104 8h56v4h-56zM24 12h116v4h-116zM4 16h40v4h-40zM80 16h56v4h-56zM0 20h32v4h-32zM96 20h36v4h-36zM100 24h32v4h-32zM100 28h8v4h-8zM112 28h16v4h-16zM96 32h8v4h-8zM112 32h12v4h-12zM100 36h4v4h-4zM112 36h4v4h-4zM100 40h8v4h-8zM100 44h8v4h-8z',
  },
  dilophosaurus: {
    width: 192,
    height: 60,
    path: 'M176 0h12v4h-12zM168 4h24v4h-24zM120 8h8v4h-8zM132 8h60v4h-60zM100 12h92v4h-92zM56 16h128v4h-128zM20 20h144v4h-144zM180 20h4v4h-4zM8 24h12v4h-12zM84 24h72v4h-72zM0 28h8v4h-8zM100 28h48v4h-48zM108 32h8v4h-8zM120 32h12v4h-12zM144 32h4v4h-4zM104 36h12v4h-12zM120 36h12v4h-12zM144 36h4v4h-4zM96 40h12v4h-12zM120 40h8v4h-8zM144 40h4v4h-4zM96 44h4v4h-4zM124 44h8v4h-8zM144 44h4v4h-4zM92 48h8v4h-8zM128 48h8v4h-8zM92 52h4v4h-4zM132 52h12v4h-12zM92 56h8v4h-8z',
  },
  brachiosaurus: {
    width: 108,
    height: 128,
    path: 'M8 0h12v4h-12zM4 4h16v4h-16zM0 8h20v4h-20zM0 12h12v4h-12zM0 16h12v4h-12zM0 20h12v4h-12zM0 24h12v4h-12zM0 28h12v4h-12zM0 32h12v4h-12zM0 36h12v4h-12zM4 40h12v4h-12zM4 44h16v4h-16zM8 48h12v4h-12zM8 52h20v4h-20zM12 56h20v4h-20zM12 60h28v4h-28zM16 64h28v4h-28zM16 68h32v4h-32zM20 72h36v4h-36zM20 76h44v4h-44zM20 80h48v4h-48zM20 84h48v4h-48zM20 88h52v4h-52zM20 92h56v4h-56zM24 96h52v4h-52zM20 100h16v4h-16zM40 100h40v4h-40zM20 104h16v4h-16zM44 104h20v4h-20zM72 104h12v4h-12zM20 108h16v4h-16zM44 108h20v4h-20zM76 108h12v4h-12zM20 112h16v4h-16zM44 112h20v4h-20zM84 112h8v4h-8zM20 116h8v4h-8zM48 116h16v4h-16zM88 116h8v4h-8zM48 120h16v4h-16zM92 120h12v4h-12zM48 124h8v4h-8zM104 124h4v4h-4z',
  },
} satisfies Record<string, Drawing>

export type DinoName = keyof typeof DINO_DRAWINGS

export interface Dino {
  readonly name: string
  readonly width: number
  readonly height: number
  readonly path?: string
  readonly turned?: boolean
}

export const DINOS: readonly [Dino, ...Dino[]] = [
  { name: 'T. rex', width: DINO_DRAWINGS.rex.width, height: DINO_DRAWINGS.rex.height },
  { name: 'Triceratops', ...DINO_DRAWINGS.triceratops },
  { name: 'Brachiosaurus', ...DINO_DRAWINGS.brachiosaurus, turned: true },
  { name: 'Spinosaurus', ...DINO_DRAWINGS.spinosaurus },
  { name: 'Parasaurolophus', ...DINO_DRAWINGS.parasaurolophus },
  { name: 'Ankylosaurus', ...DINO_DRAWINGS.ankylosaurus, turned: true },
  { name: 'Carnotaurus', ...DINO_DRAWINGS.carnotaurus },
  { name: 'Raptor', ...DINO_DRAWINGS.raptor },
]

export const INKS = ['green', 'amber', 'rose', 'blue', 'violet', 'orange'] as const
export type Ink = (typeof INKS)[number]

export interface Guest {
  name: string
  dino: Dino
  ink: Ink
}
const guest = shallowRef<Guest>()
export const visitor = shallowReadonly(guest)
export const welcome = (rex: Guest): void => {
  guest.value = rex
}
