import { expectTypeOf } from 'vitest'
import type { SystemProperties } from '../../styled-system/types'

type PropertiesThatAccept<Raw> = {
  [Name in keyof SystemProperties]-?: Raw extends SystemProperties[Name] ? Name : never
}[keyof SystemProperties]

expectTypeOf<PropertiesThatAccept<'raw value'>>().toBeNever()
expectTypeOf<PropertiesThatAccept<'[13px]'>>().toBeNever()
expectTypeOf<PropertiesThatAccept<37>>().toBeNever()
